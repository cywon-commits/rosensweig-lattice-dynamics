"""Node-motion (ALE) acoustic degrees of freedom for the BEM Bloch problem.

In the height representation (bem.bloch) a translation of the pattern is the nodal field
t = d zeta0/dx. At a sharp tip the discrete problem is not invariant under it: the exact
derivative of the discrete residual along t is of order 100 at mu_r = 10 (98 % within 0.006 of
the tip). A rigid shift of the nodes, with their heights carried, leaves every discrete
operator unchanged (the BEM integrals depend only on differences of points; the FE tension and
the gradient stencils only on the local geometry): residual change 1e-4.

Here the acoustic part of a Bloch perturbation exp(i q.x) e_k is carried by node motion near
the tip and by heights elsewhere:

    node motion  phi(x) (1 + i q.x) e_k      (phi = 1 for r < r1, C2 step to 0 at r2),
    heights      -[1 - exp(-i q.x) (phi + i q.psi)] d_k zeta0     (periodic parts),

with psi_j = phi x_j. The node-motion responses K_phi, K_psi (periodic, q-independent) are the
exact derivatives of the full-mesh discrete residual (central differences of node positions);
the height part uses the Bloch Hessian. The displacement is P1-interpolated to the midside
nodes, because the FE operators assume straight-sided elements. The direct-form operator is

    U''_ALE(q) = H(q) (1 - T P) - K(q) P,   P = (T^T W T)^-1 T^T W,

with K(q) the response to the Bloch node shift and K(0) (discretisation error of the far field,
like the Goldstone residual at mu_r = 3) subtracted.
"""

import copy

import numpy as np

from .dn import BEMSurface
from .mesh import _blend
from .static import BEMHex


class BEMHexFull(BEMHex):
    """The BEMHex discretisation on the full mesh (no C6v reduction): u = nodal zeta."""

    def __init__(self, *a, **k):
        super().__init__(*a, **k)
        N = self.mesh.N
        self.E = np.eye(N)
        self.rep = np.arange(N)
        self.N = self.M = N
        self.wmE = self.wm

    def _ops(self, u, kp):
        surf = BEMSurface(self.mesh, kp * u, sym=False, **self.bem_kw)
        Gl, Gu = surf.dn_matrices()
        G = lambda Mx: (lambda f: kp * (Mx @ f))
        d = lambda D, s=kp: (lambda f: s * (D @ f))
        return dict(z=u, surf=surf, Gl=Gl, Gu=Gu, Glf=G(Gl), Guf=G(Gu), dx=d(self.Dx), dy=d(self.Dy),
                    dxx=d(self.Dxx, kp**2), dxy=d(self.Dxy, kp**2), dyy=d(self.Dyy, kp**2))

    def g(self, z, kp=1.0):
        """Nodal residual zeta + tension - traction (without the multiplier)."""
        zeta, xi, f, ten = self.fields(z, kp, tangent=False)
        return zeta.v + ten.v - f.v


_CACHES = ("_grad", "_geofit", "_lookup", "_ainv", "_orbits", "_massw", "_fit0", "_fe", "_ctree")


def node_disp(mesh, disp):
    """disp(x) at the element vertices, P1-interpolated to the midside nodes.
    Returns (element displacements Ne x 6 x 2, nodal displacements N x 2)."""
    Dv = disp(mesh.elem_xy[:, :3])
    De = np.concatenate([Dv, (Dv[:, [0]] + Dv[:, [1]]) / 2, (Dv[:, [1]] + Dv[:, [2]]) / 2,
                         (Dv[:, [2]] + Dv[:, [0]]) / 2], 1)
    Dn = np.zeros((mesh.N, 2))
    Dn[mesh.elem_dof.ravel()] = De.reshape(-1, 2)
    return De, Dn


def moved(mesh, disp):
    """Copy of the mesh with the nodes moved by node_disp(mesh, disp) (lattice unchanged)."""
    m = copy.copy(mesh)
    for k in _CACHES:
        m.__dict__.pop(k, None)
    De, Dn = node_disp(mesh, disp)
    m.elem_xy = mesh.elem_xy + De
    m.xy = mesh.xy + Dn
    N = m.N
    m._orbits = dict(perm=None, rep=np.arange(N), orbit=np.arange(N), E=np.eye(N), size=np.ones(N))
    return m


def cutoff(x, r1, r2):
    return 1.0 - _blend(np.hypot(x[..., 0], x[..., 1]), r1, r2)


def node_response(model, z, field, h=1e-6):
    """Exact derivative of the full-mesh residual under node motion h * field(x) (carried heights)."""
    mu, eps = model.mu, model.eps
    gp = BEMHexFull(moved(model.mesh, lambda x: h * field(x)), mu=mu, eps=eps).g(z)
    gm = BEMHexFull(moved(model.mesh, lambda x: -h * field(x)), mu=mu, eps=eps).g(z)
    return (gp - gm) / (2 * h)


def ale_responses(model, y, r1, r2, order=1, h=1e-6, verbose=False):
    """Node-motion responses for the Bloch acoustic dofs: K_phi (N x 2, columns e_x, e_y),
    K_psi[j] (N x 2: field phi x_j e_k), and the nodal (P1) values phi_n, psi_n[j]."""
    z = model.E @ y[:-1]
    ex = np.eye(2)
    out = dict(r1=r1, r2=r2)
    out["K_phi"] = np.c_[[node_response(model, z, lambda x, k=k: cutoff(x, r1, r2)[..., None] * ex[k], h)
                          for k in (0, 1)]].T
    out["phi_n"] = node_disp(model.mesh, lambda x: cutoff(x, r1, r2)[..., None] * ex[0])[1][:, 0]
    if verbose:
        print("  K_phi done", flush=True)
    if order >= 1:
        for j in (0, 1):
            f = lambda x, k, j=j: (cutoff(x, r1, r2) * x[..., j])[..., None] * ex[k]
            out[f"K_psi{j}"] = np.c_[[node_response(model, z, lambda x, k=k: f(x, k), h) for k in (0, 1)]].T
            out[f"psi{j}_n"] = node_disp(model.mesh, lambda x: f(x, 0))[1][:, 0]
            if verbose:
                print(f"  K_psi{j} done", flush=True)
    return out


def ale_local(resp, H0, T, xy, rcut=2.0):
    """Node-motion responses minus the q = 0 Hessian of their Eulerian height equivalents
    (-phi t, -psi_j t): localised at the tip (rows beyond rcut dropped). H0(V) applies the q = 0
    height Hessian (tip correction included). Returns dict(D_phi, D_psi0, D_psi1, K0) with
    K0 = D_phi - H0 t the node-motion Goldstone residual."""
    r = np.linalg.norm(xy, axis=1)
    mask = (r < rcut).astype(float)[:, None]
    out = dict(D_phi=(resp["K_phi"] + H0(resp["phi_n"][:, None] * T)) * mask)
    if "K_psi0" in resp:
        for j in (0, 1):
            out[f"D_psi{j}"] = (resp[f"K_psi{j}"] + H0(resp[f"psi{j}_n"][:, None] * T)) * mask
    out["K0"] = out["D_phi"] - H0(T)
    return out


def ale_K(bloch, H, T, loc):
    """Response (periodic parts, N x 2) to the Bloch acoustic mode with node motion at the tip:
    exp(-i q.x) (D_phi + i q_j D_psi_j - K0) - H(q) (exp(-i q.x) t). The localised parts are
    Bloch-summed by the phase alone; the Eulerian remainder of the mode is the phased translation."""
    q = bloch.q
    e = np.exp(-1j * (bloch.model.mesh.xy @ q))
    Dn = loc["D_phi"].astype(complex) - loc["K0"]
    if "D_psi0" in loc:
        Dn = Dn + 1j * (q[0] * loc["D_psi0"] + q[1] * loc["D_psi1"])
    return e[:, None] * Dn - H @ (e[:, None] * T)


def ale_operator(H, K, T, W, xy, q):
    """U''_ALE = H (1 - Tq P) - K P with Tq = exp(-i q.x) t and P the W-orthogonal projection on
    Tq. The phase makes the acoustic subspace covariant under the little group of q (it restores
    the K-point degeneracy)."""
    Tq = np.exp(-1j * (xy @ q))[:, None] * T
    P = np.linalg.solve(T.T @ (W[:, None] * T), (W[:, None] * Tq).conj().T)
    return H - (H @ Tq) @ P - K @ P


def continuum_q0(bloch):
    """Switch a BEMBloch to the q = 0 linearisation on the full mesh (as BEMBloch.goldstone)."""
    m = bloch.model
    z = bloch.ops["z"]
    s0 = BEMSurface(m.mesh, bloch.kp * z, sym=False, **m.bem_kw)
    bloch.Glq, bloch.Guq = s0.dn_matrices()
    bloch.q = np.zeros(2)
    kp = bloch.kp
    bloch.dxq = lambda f: kp * (m.Dx @ f)
    bloch.dyq = lambda f: kp * (m.Dy @ f)
    bloch._q0 = True
    return bloch


def tip_correction(model, y, rmax, bloch0, h=1e-6, verbose=False):
    """Delta = (exact discrete - continuum) Hessian columns for the nodes within rmax of the tip:
    central differences of the full-mesh residual for one node per C6v orbit, expanded by the
    node permutations of the group. Returns a dense N x N matrix (zero outside those columns).
    bloch0: a BEMBloch switched to q = 0 by continuum_q0."""
    from .mesh import c6v_orbits
    mesh = model.mesh
    N = mesh.N
    z = model.E @ y[:-1]
    full = BEMHexFull(mesh, mu=model.mu, eps=model.eps)
    perm = c6v_orbits(mesh)["perm"]
    r = np.linalg.norm(mesh.xy[model.rep], axis=1)
    reps = model.rep[r < rmax]
    D = np.zeros((N, N))
    for j in reps:
        e = np.zeros(N)
        e[j] = h
        col = (full.g(z + e) - full.g(z - e)) / (2 * h)
        E1 = np.zeros((N, 1), complex)
        E1[j, 0] = 1.0
        col = col - bloch0._hessian(E1).real[:, 0]
        for g in range(perm.shape[0]):
            D[perm[g], perm[g, j]] = col
        if verbose:
            print(f"  tip column {j} done", flush=True)
    return D


def bloch_phase(D, xy, q):
    """Periodic-part form of a tip-localised correction at Bloch q (nearest images)."""
    e = np.exp(-1j * (xy @ q))
    return (e[:, None] * D) * e.conj()[None, :]


def _moved_vertex(mesh, j, dx):
    """Mesh with vertex dof j moved horizontally by dx and the midsides of its edges by dx/2."""
    m = copy.copy(mesh)
    for k in _CACHES:
        m.__dict__.pop(k, None)
    N = mesh.N
    V = np.zeros((N, 2))
    V[j] = dx
    Dv = V[mesh.elem_dof[:, :3]]
    De = np.concatenate([Dv, (Dv[:, [0]] + Dv[:, [1]]) / 2, (Dv[:, [1]] + Dv[:, [2]]) / 2,
                         (Dv[:, [2]] + Dv[:, [0]]) / 2], 1)
    Dn = np.zeros((N, 2))
    Dn[mesh.elem_dof.ravel()] = De.reshape(-1, 2)
    m.elem_xy = mesh.elem_xy + De
    m.xy = mesh.xy + Dn
    m._orbits = dict(perm=None, rep=np.arange(N), orbit=np.arange(N), E=np.eye(N), size=np.ones(N))
    return m, Dn


def tip_node_correction(model, y, rc, bloch0, h=1e-6, verbose=False):
    """Node-coordinate dofs near the tip (r < rc): vertex nodes move along the static normal
    (the midsides of their edges follow horizontally, P1), midside nodes move vertically. Their
    columns are exact (central differences of the full-mesh residual, one node per C6v orbit,
    expanded by the group). Returns (D, EE): D (N x N) = exact column - continuum Hessian of the
    Eulerian height equivalent, on the tip dofs; EE (N x N) maps dofs to Eulerian nodal heights
    (identity outside the vertex tip dofs). The height-space operator is H(q) + D_q EE^-1."""
    from .mesh import c6v_orbits
    mesh = model.mesh
    N = mesh.N
    z = model.E @ y[:-1]
    zx, zy = model.Dx @ z, model.Dy @ z
    s = np.sqrt(1 + zx**2 + zy**2)
    nrm = np.c_[-zx / s, -zy / s, 1 / s]
    vert = np.zeros(N, bool)
    vert[mesh.elem_dof[:, :3].ravel()] = True
    perm = c6v_orbits(mesh)["perm"]
    r = np.linalg.norm(mesh.xy[model.rep], axis=1)
    full = BEMHexFull(mesh, mu=model.mu, eps=model.eps)
    D = np.zeros((N, N))
    EE = np.eye(N)
    for j in model.rep[r < rc]:
        if vert[j]:
            gs = []
            for sg in (1, -1):
                mm, _ = _moved_vertex(mesh, j, sg * h * nrm[j, :2])
                zz = z.copy()
                zz[j] += sg * h * nrm[j, 2]
                gs.append(BEMHexFull(mm, mu=model.mu, eps=model.eps).g(zz))
            col = (gs[0] - gs[1]) / (2 * h)
            _, Dn = _moved_vertex(mesh, j, nrm[j, :2])
            eE = -(zx * Dn[:, 0] + zy * Dn[:, 1])
            eE[j] += nrm[j, 2]
        else:
            e = np.zeros(N)
            e[j] = h
            col = (full.g(z + e) - full.g(z - e)) / (2 * h)
            eE = np.zeros(N)
            eE[j] = 1.0
        col = col - bloch0._hessian(eE[:, None].astype(complex)).real[:, 0]
        for g in range(perm.shape[0]):
            D[perm[g], perm[g, j]] = col
            EE[:, perm[g, j]] = 0.0
            EE[perm[g], perm[g, j]] = eE
        if verbose:
            print(f"  tip dof {j} ({'normal' if vert[j] else 'vertical'}) done", flush=True)
    return D, EE
