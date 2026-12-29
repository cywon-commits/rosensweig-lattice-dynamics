"""Dirichlet-Neumann operators of a periodic graph surface by the boundary-element method.

For the region below the surface (fluid, phi decaying to a constant phi_inf downward) and
above it (air), Green's identity with the periodic Green's function gives, at collocation
points x on S (n = upward normal, D the double layer with that normal):

    below:  c(x) psi(x) + (D psi)(x) = (S sigma)(x) + phi_inf / 2,   sigma = d phi / dn
    above:  c+(x) psi(x) - (D psi)(x) = (S sigma+)(x) + phi_inf+ / 2,  sigma+ = -d phi / dn

with int_S sigma dS = 0 (no flux through the far boundary). The free terms follow from the
constant solution: c = 1/2 - D1, c+ = 1/2 + D1 (D1 = D applied to 1), which makes both
equations exact for constants at any discretisation. The DN operators in the convention
of the spectral code (G psi = phi_z - grad zeta . grad phi = sqrt(1 + |grad zeta|^2) dphi/dn):

    G(zeta) psi  = sqrt(1 + |grad zeta|^2) sigma,     G(-zeta) psi = sqrt(1 + |grad zeta|^2) sigma+.
"""

import numpy as np

from .green import Table
from .mesh import gradient_operator, geometry_fit, geometry_coeffs, c6v_orbits
from .assemble import assemble, assemble_q, surface_weights, tri_rule, gauss01

_TABLES = {}


def get_table(lat, zspan, h=0.1, q=None):
    """Cached G_reg table for vertical separations |dz| <= zspan (rounded up); q: Bloch."""
    Z = 0.5 * np.ceil(2 * (zspan + 0.25))
    qk = None if q is None else tuple(np.round(np.asarray(q, float), 14))
    key = lat.key + (Z, h, qk)
    if key not in _TABLES:
        if len(_TABLES) > 6:
            _TABLES.pop(next(iter(_TABLES)))
        _TABLES[key] = Table(lat, (-Z, Z), h=h, q=q)
    return _TABLES[key]


class BEMSurface:
    """Layer potentials of the periodic graph z = zeta (nodal values) on `mesh`.

    sym=False: full N x N operators on nodal values.
    sym=True:  zeta must be C6v-invariant; only the orbit representatives are collocated
               and the operators act on invariant functions (M x M, values at the
               representatives), 12x cheaper to assemble."""

    def __init__(self, mesh, zeta, n_far=4, n_duffy=12, eta=5.0, maxdepth=8, table_h=0.1,
                 sym=False, n_reg=2):
        self.mesh = mesh
        self.zeta = np.asarray(zeta, float)
        lat = mesh.lat
        z = self.zeta
        if sym:
            o = c6v_orbits(mesh)
            rows, E = o["rep"], o["E"]
        else:
            rows, E = np.arange(mesh.N), None
        self.rows, self.E = rows, E
        self.tgt = np.ascontiguousarray(np.c_[mesh.xy, z][rows])
        X = np.concatenate([mesh.elem_xy, z[mesh.elem_dof][..., None]], -1)   # Ne x 6 x 3
        self.X = np.ascontiguousarray(X)
        g = geometry_fit(mesh)
        C = geometry_coeffs(mesh, z)
        self.GE = np.ascontiguousarray(np.c_[g["centres"], g["scales"], C])
        cen = X.mean(1)
        rad = np.sqrt(np.max(np.sum((X - cen[:, None]) ** 2, -1), 1))
        tab = get_table(lat, z.max() - z.min(), table_h)
        hrad = np.sqrt(np.max(np.sum((X[..., :2] - cen[:, None, :2]) ** 2, -1), 1))
        if hrad.max() > 0.6:   # horizontal reach of an element beyond the WS cell vs table margin
            raise ValueError("elements too large for the G_reg table margin; refine the mesh")
        RU, RV, RW = tri_rule(n_far)
        DS, DW = gauss01(n_duffy)
        S, D = assemble(self.tgt, np.ascontiguousarray(rows), mesh.N, self.X, self.GE,
                        mesh.elem_dof, cen, rad, lat.a, np.linalg.inv(lat.a), tab.data,
                        tab.x0, tab.h, tab.tm, RU, RV, RW, DS, DW, eta, maxdepth,
                        *tri_rule(n_reg))
        w = surface_weights(self.X, self.GE, mesh.elem_dof, mesh.N, RU, RV, RW)
        self.D1 = D.sum(1)
        if sym:
            S, D, w = S @ E, D @ E, w @ E
        self.S, self.D, self.w = S, D, w
        Dx, Dy = gradient_operator(mesh)
        self.zx, self.zy = Dx @ z, Dy @ z
        self.fac = np.sqrt(1 + self.zx**2 + self.zy**2)[rows]
        self.n = len(rows)
        self._lu = None

    def _system(self):
        if self._lu is None:
            from scipy.linalg import lu_factor
            n = self.n
            A = np.zeros((n + 1, n + 1))
            A[:n, :n] = self.S
            A[:n, n] = 0.5
            A[n, :n] = self.w
            self._lu = lu_factor(A)
        return self._lu

    def _solve(self, rhs):
        from scipy.linalg import lu_solve
        n = self.n
        r = np.zeros((n + 1,) + rhs.shape[1:], rhs.dtype)
        r[:n] = rhs
        return lu_solve(self._system(), r)[:n]

    def dn_matrices(self):
        """(G(zeta), G(-zeta)) as matrices on nodal values (on invariant functions if sym)."""
        I = np.eye(self.n)
        low = self._solve((0.5 - self.D1)[:, None] * I + self.D)
        up = self._solve((0.5 + self.D1)[:, None] * I - self.D)
        return self.fac[:, None] * low, self.fac[:, None] * up

    def flux_integral(self, f):
        return self.w @ f


class BEMSurfaceQ:
    """DN operators of the periodic graph z = zeta on Bloch functions exp(i q.x) f(x), acting
    on the periodic parts f (nodal values, full N x N, complex). q in mesh units.

    Green's identity with the Bloch Green's function (green.py) gives the same equations as
    for q = 0 with S, D replaced by their Bloch versions (assemble_q) and without the far
    constant phi_inf and the flux constraint (the q != 0 problem has no constant mode). The
    free terms c = 1/2 - D1, c+ = 1/2 + D1 are geometric (solid angle), with D1 = D_0 1 from
    the q = 0 operator: pass it as `D1` (full N vector), e.g. E @ BEMSurface(sym=True).D1."""

    def __init__(self, mesh, zeta, q, D1, n_far=4, n_duffy=12, eta=5.0, maxdepth=8,
                 table_h=0.1, n_reg=2):
        self.mesh = mesh
        self.q = np.asarray(q, float)
        z = np.asarray(zeta, float)
        self.zeta = z
        lat = mesh.lat
        rows = np.arange(mesh.N)
        tgt = np.ascontiguousarray(np.c_[mesh.xy, z])
        X = np.ascontiguousarray(np.concatenate([mesh.elem_xy, z[mesh.elem_dof][..., None]], -1))
        g = geometry_fit(mesh)
        C = geometry_coeffs(mesh, z)
        GE = np.ascontiguousarray(np.c_[g["centres"], g["scales"], C])
        cen = X.mean(1)
        rad = np.sqrt(np.max(np.sum((X - cen[:, None]) ** 2, -1), 1))
        tab = get_table(lat, z.max() - z.min(), table_h, q=self.q)
        RU, RV, RW = tri_rule(n_far)
        DS, DW = gauss01(n_duffy)
        S, D = assemble_q(tgt, rows, mesh.N, X, GE, mesh.elem_dof, cen, rad, lat.a,
                          np.linalg.inv(lat.a), tab.data, tab.x0, tab.h, tab.tm, RU, RV, RW,
                          DS, DW, eta, maxdepth, *tri_rule(n_reg), self.q)
        self.S, self.D = S, D
        self.D1 = np.asarray(D1, float)
        Dx, Dy = gradient_operator(mesh)
        zx, zy = Dx @ z, Dy @ z
        self.fac = np.sqrt(1 + zx**2 + zy**2)

    def dn_matrices(self):
        """(G_q(zeta), G_q(-zeta)) on periodic parts of Bloch functions (N x N complex)."""
        from scipy.linalg import lu_factor, lu_solve
        lu = lu_factor(self.S)
        I = np.eye(len(self.D1))
        low = lu_solve(lu, (0.5 - self.D1)[:, None] * I + self.D)
        up = lu_solve(lu, (0.5 + self.D1)[:, None] * I - self.D)
        return self.fac[:, None] * low, self.fac[:, None] * up
