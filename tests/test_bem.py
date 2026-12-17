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
