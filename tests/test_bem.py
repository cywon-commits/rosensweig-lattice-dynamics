"""Boundary-element DN operators: Green's function, mesh, quadrature, DN accuracy."""

import numpy as np
import pytest

pytest.importorskip("numba")
pytest.importorskip("scipy")

from rosensweig_ld.bem.green import Lattice, ewald, spectral, Table
from rosensweig_ld.bem.mesh import HexMesh, gradient_operator
from rosensweig_ld.bem.dn import BEMSurface

RNG = np.random.default_rng(3)


def _pts(lat, n, zlo=0.3, zhi=1.5):
    xy = (RNG.random((n, 2)) - 0.5) @ lat.a.T
    z = RNG.uniform(zlo, zhi, n) * RNG.choice([-1, 1], n)
    return np.c_[xy, z]


@pytest.mark.parametrize("q", [None, (0.13, 0.05)])
def test_ewald_matches_spectral_sum(q):
    lat = Lattice(1.0)
    d = _pts(lat, 20)
    G, _ = ewald(lat, d, q=q)
    assert np.abs(G - spectral(lat, d, q=q)).max() < 1e-12


def test_ewald_independent_of_split_and_gradient():
    lat = Lattice(0.95)
    d = _pts(lat, 10, 0.0, 1.0)
    G1, g1 = ewald(lat, d, xi=0.4)
    G2, _ = ewald(lat, d, xi=0.9)
    assert np.abs(G1 - G2).max() < 1e-12
    h = 1e-5
    for c in range(3):
        e = np.zeros(3); e[c] = h
        fd = (ewald(lat, d + e, grad=False)[0] - ewald(lat, d - e, grad=False)[0]) / (2 * h)
        assert np.abs(fd - g1[:, c]).max() < 1e-8


def test_ewald_periodic_and_bloch_phase():
    lat = Lattice(1.0)
    d = _pts(lat, 8)
    R = lat.a[0] + 2 * lat.a[1]
    sh = d + np.r_[R, 0.0]
    assert np.abs(ewald(lat, sh)[0] - ewald(lat, d)[0]).max() < 1e-12
    q = np.array([0.2, -0.1])
    Gq, _ = ewald(lat, d, q=q)
    Gs, _ = ewald(lat, sh, q=q)
    assert np.abs(Gs - np.exp(1j * q @ R) * Gq).max() < 1e-12


def test_table_interpolation():
    lat = Lattice(1.0)
    tab = Table(lat, (-0.5, 0.5), h=0.1)
    d = _pts(lat, 30, 0.0, 0.5)
    G, g = ewald(lat, d)
    r = np.linalg.norm(d, axis=1)
    reg = G - 1 / (4 * np.pi * r)
    out = tab(d)
    assert np.abs(out[:, 0] - reg).max() < 1e-7
    assert np.abs(out[:, 1:] - (g + d / (4 * np.pi * r[:, None] ** 3))).max() < 1e-6


def test_mesh_area_and_gradient_order():
    lat = Lattice(1.0)
    errs = []
    for n in (8, 16):
        m = HexMesh(n, 1.0)
        assert m.N == 12 * n * n
        assert abs(m.area.sum() - lat.area) < 1e-10 * lat.area
        Dx, Dy = gradient_operator(m)
        G = lat.b[0]
        f = np.cos(m.xy @ G)
        errs.append(np.abs(Dx @ f + G[0] * np.sin(m.xy @ G)).max())
    assert errs[1] < errs[0] / 8      # at least O(h^3)


def test_flat_surface_dn_is_abs_k():
    m = HexMesh(8, 1.0)
    B = BEMSurface(m, np.zeros(m.N))
    Gl, Gu = B.dn_matrices()
    assert np.abs(Gl @ np.ones(m.N)).max() < 1e-9
    lat = m.lat
    for G, tol in ((lat.b[0], 5e-4), (lat.b[0] + lat.b[1], 5e-4), (2 * lat.b[0], 4e-3)):
        k = np.linalg.norm(G)
        psi = np.cos(m.xy @ G)
        for D in (Gl, Gu):
            assert np.abs(D @ psi - k * psi).max() < tol * k


def test_wavy_surface_exact_harmonic_traces():
    """phi = exp(i G.x +- |G| z) restricted to a smooth periodic graph: the BEM DN maps
    reproduce (|G| -+ i G.grad zeta) psi, at high order in h."""
    lat = Lattice(1.0)
    B1, B2 = lat.b[0], lat.b[1]
    errs = []
    for n in (8, 12):
        m = HexMesh(n, 1.0)
        x = m.xy
        z = 0.35 * (np.cos(x @ B1) + np.cos(x @ B2) + np.cos(x @ (B1 + B2)))
        gz_x = -0.35 * (B1[0] * np.sin(x @ B1) + B2[0] * np.sin(x @ B2) + (B1 + B2)[0] * np.sin(x @ (B1 + B2)))
        gz_y = -0.35 * (B1[1] * np.sin(x @ B1) + B2[1] * np.sin(x @ B2) + (B1 + B2)[1] * np.sin(x @ (B1 + B2)))
        Gl, Gu = BEMSurface(m, z).dn_matrices()
        k = np.linalg.norm(B1)
        gz = B1[0] * gz_x + B1[1] * gz_y
        pl = np.exp(1j * x @ B1 + k * z)
        pu = np.exp(1j * x @ B1 - k * z)
        el = np.abs(Gl @ pl - (k - 1j * gz) * pl).max() / np.abs(pl).max()
        eu = np.abs(Gu @ pu - (k + 1j * gz) * pu).max() / np.abs(pu).max()
        errs.append(max(el, eu))
    assert errs[1] < 2e-3
    assert errs[1] < errs[0] / 3      # better than O(h^2) (ratio 2.25)


# ------------------------------------------------------------ statics on the mesh
from rosensweig_ld.bem.mesh import c6v_orbits, deformed, mass_weights
from rosensweig_ld.bem.static import BEMHex


def _hex_surface(m, amp=0.3):
    B1, B2 = m.lat.b
    x = m.xy
    return amp * (np.cos(x @ B1) + np.cos(x @ B2) + np.cos(x @ (B1 + B2)))


def test_orbits_and_mass_weights():
    m = HexMesh(6, 1.4)
    o = c6v_orbits(m)
    assert set(np.unique(o["size"])) <= {1, 2, 3, 6, 12}    # 2, 3: WS corners, edge midpoints
    z = _hex_surface(m)
    assert np.allclose(z[o["perm"]], z[None], atol=1e-12)        # invariant surface
    w = mass_weights(m)
    assert abs(w.sum() - m.lat.area) < 1e-10
    assert abs(w @ z) < 1e-3 * m.lat.area                         # mean of cosines ~ 0
    d = deformed(m, np.diag([1.02, 0.98]))
    od = c6v_orbits(d)
    assert od["perm"].shape[0] == 4 and abs(mass_weights(d).sum() - d.lat.area) < 1e-10


def test_symmetric_assembly_matches_full():
    m = HexMesh(6, 1.4)
    z = _hex_surface(m)
    Gl, Gu = BEMSurface(m, z).dn_matrices()
    S = BEMSurface(m, z, sym=True)
    gl, gu = S.dn_matrices()
    psi = np.exp(0.5 * z)
    r = S.rows
    assert np.abs((Gl @ psi)[r] - gl @ psi[r]).max() < 1e-4 * np.abs(Gl @ psi).max()
    assert np.abs((Gu @ psi)[r] - gu @ psi[r]).max() < 1e-4 * np.abs(Gu @ psi).max()


def test_flat_state_traction_and_balance():
    """zeta = 0: f = (mu - 1) mu H_i^2 / 2 (normal field only), balanced by lambda."""
    mod = BEMHex(mu=3.0, eps=0.1, n=6)
    y = np.zeros(mod.M + 1)
    _, _, f, _ = mod.fields(y[:-1], 1.0, tangent=False)
    f0 = 0.5 * (mod.mu - 1) * mod.mu * mod.H_i**2
    assert np.abs(f.v - f0).max() < 1e-10
    y[-1] = f0
    assert np.abs(mod.residual(y, 1.0, tangent=False)).max() < 1e-10


def test_shape_derivative_jacobian_close_to_fd():
    """The Lannes-type Jacobian (GMRES preconditioner) approximates the discrete one."""
    mod = BEMHex(mu=2.0, eps=0.0, n=6)
    u = _hex_surface(mod.mesh, 0.15)[mod.rep]
    y = np.r_[u, 2.0]
    F, J, _ = mod.residual(y, 1.0)
    v = np.random.default_rng(1).standard_normal(len(y))
    fd = mod.jvp(y, 1.0, v, F0=F)
    assert np.linalg.norm(J @ v - fd) < 0.1 * np.linalg.norm(fd)


def test_fe_tension_stiff_at_grid_scale():
    """P2 weak-form Laplacian (L2-projected): exact star eigenvalues |G|^2 = 1, 3, 4, 7 on
    invariant functions and grid-scale stiffness ~ 1/h^2 (the patch-fit stencil saturates)."""
    from rosensweig_ld.bem.mesh import fe_operators, hessian_operator
    m = HexMesh(10, 1.4)
    fe = fe_operators(m)
    o = c6v_orbits(m)
    E, rep = o["E"], o["rep"]
    K = fe["GxT"] @ (fe["w"][:, None] * (fe["Gx"] @ E)) + fe["GyT"] @ (fe["w"][:, None] * (fe["Gy"] @ E))
    L = fe["Mlu"].solve(np.asarray(K))[rep]
    w = np.sort(np.linalg.eigvals(L).real)
    assert np.allclose(w[:5], [0, 1, 3, 4, 7], atol=0.02)
    Dxx, _, Dyy = hessian_operator(m)
    Ls = -np.asarray(((Dxx + Dyy) @ E))[rep]
    assert w[-1] > 3 * np.linalg.eigvals(Ls).real.max()


def test_interpolate_between_meshes():
    """P2 transfer of a periodic field between differently graded meshes, any point."""
    from rosensweig_ld.bem.mesh import interpolate
    a, b = HexMesh(12, 1.4), HexMesh(10, 2.0)
    G = np.array([[1, 0], [-0.5, np.sqrt(3) / 2], [0.5, np.sqrt(3) / 2]])

    def f(xy):
        return sum(np.cos(xy @ g) for g in G)

    assert np.abs(interpolate(a, f(a.xy), b.xy) - f(b.xy)).max() < 3e-3
    pts = np.random.default_rng(0).uniform(-20, 20, (200, 2))
    assert np.abs(interpolate(a, f(a.xy), pts) - f(pts)).max() < 3e-3


# ------------------------------------------------------------ Bloch DN operators
from rosensweig_ld.bem.dn import BEMSurfaceQ


@pytest.mark.parametrize("q", [(0.21, 0.07), (0.5, 0.0)])
def test_bloch_dn_flat_and_wavy(q):
    """Flat surface: G_q acts on the periodic part of exp(i(q+G).x) as |q+G|. Wavy surface:
    phi = exp(i k.x +- |k| z), k = q + G, gives (|k| -+ i k.grad zeta) psi."""
    q = np.asarray(q)
    m = HexMesh(10, 1.0)
    x = m.xy
    B1, B2 = m.lat.b
    S0 = BEMSurface(m, np.zeros(m.N))
    Gl, Gu = BEMSurfaceQ(m, np.zeros(m.N), q, S0.D1).dn_matrices()
    for G in (0 * B1, B1, B1 + B2):
        k = np.linalg.norm(q + G)
        f = np.exp(1j * x @ G)
        for D in (Gl, Gu):
            assert np.abs(D @ f - k * f).max() < 2e-3 * k
    z = 0.3 * (np.cos(x @ B1) + np.cos(x @ B2) + np.cos(x @ (B1 + B2)))
    gx = -0.3 * (B1[0] * np.sin(x @ B1) + B2[0] * np.sin(x @ B2) + (B1 + B2)[0] * np.sin(x @ (B1 + B2)))
    gy = -0.3 * (B1[1] * np.sin(x @ B1) + B2[1] * np.sin(x @ B2) + (B1 + B2)[1] * np.sin(x @ (B1 + B2)))
    S0 = BEMSurface(m, z)
    Gl, Gu = BEMSurfaceQ(m, z, q, S0.D1).dn_matrices()
    k = q + B1
    kn = np.linalg.norm(k)
    gz = k[0] * gx + k[1] * gy
    e = np.exp(1j * x @ B1)                       # periodic part of exp(i k.x)
    pl, pu = e * np.exp(kn * z), e * np.exp(-kn * z)
    el = np.abs(Gl @ pl - (kn - 1j * gz) * pl).max() / np.abs(pl).max()
    eu = np.abs(Gu @ pu - (kn + 1j * gz) * pu).max() / np.abs(pu).max()
    assert max(el, eu) < 5e-3


def test_ale_rigid_shift_and_p1_node_motion():
    """Node motion (bem.ale): a rigid shift of the nodes leaves the discrete residual unchanged;
    a smooth node motion phi(r) e_x (P1 at the midside nodes) matches the height perturbation
    -phi t of the same surface up to discretisation error (Lagrangian = Eulerian, g0 = const)."""
    from rosensweig_ld.bem.ale import BEMHexFull, node_response, node_disp, cutoff
    mod = BEMHex(mu=2.0, eps=0.0, n=6)
    z = _hex_surface(mod.mesh)
    full = BEMHexFull(mod.mesh, mu=2.0, eps=0.0)
    ex = np.array([1.0, 0.0])
    rigid = node_response(mod, z, lambda x: np.ones(x.shape[:-1])[..., None] * ex)
    t = mod.Dx @ z
    g0 = full.g(z)
    # the test surface is not an equilibrium: compare with the translation of the residual
    assert np.linalg.norm(rigid) < 1e-4 * np.linalg.norm(mod.Dx @ g0)
    K = node_response(mod, z, lambda x: cutoff(x, 0.5, 2.5)[..., None] * ex)
    ph = node_disp(mod.mesh, lambda x: cutoff(x, 0.5, 2.5)[..., None] * ex)[1][:, 0]
    h = 1e-6
    dH = (full.g(z - h * ph * t) - full.g(z + h * ph * t)) / (2 * h)
    lag = K - ph * (mod.Dx @ g0)          # Lagrangian -> Eulerian
    assert np.linalg.norm(lag - dH) < 0.15 * np.linalg.norm(dH)
