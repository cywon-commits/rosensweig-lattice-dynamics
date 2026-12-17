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
from .mesh import gradient_operator, geometry_fit, geometry_coeffs
from .assemble import assemble, surface_weights, tri_rule, gauss01

_TABLES = {}


def get_table(lat, zspan, h=0.1):
    """Cached G_reg table for vertical separations |dz| <= zspan (rounded up)."""
    Z = 0.5 * np.ceil(2 * (zspan + 0.25))
    key = (round(lat.kp, 12), Z, h)
    if key not in _TABLES:
        _TABLES[key] = Table(lat, (-Z, Z), h=h)
    return _TABLES[key]


class BEMSurface:
    def __init__(self, mesh, zeta, n_far=4, n_duffy=12, eta=5.0, maxdepth=8, table_h=0.1):
        self.mesh = mesh
        self.zeta = np.asarray(zeta, float)
        lat = mesh.lat
        z = self.zeta
        self.tgt = np.c_[mesh.xy, z]
        X = np.concatenate([mesh.elem_xy, z[mesh.elem_dof][..., None]], -1)   # Ne x 6 x 3
        self.X = np.ascontiguousarray(X)
        g = geometry_fit(mesh)
        C = geometry_coeffs(mesh, z)
        self.GE = np.ascontiguousarray(np.c_[g["centres"], g["scales"], C])
        cen = X.mean(1)
        rad = np.sqrt(np.max(np.sum((X - cen[:, None]) ** 2, -1), 1))
        tab = get_table(lat, z.max() - z.min())
        if rad.max() > 0.6:
            raise ValueError("elements too large for the G_reg table margin; refine the mesh")
        RU, RV, RW = tri_rule(n_far)
        DS, DW = gauss01(n_duffy)
        self.S, self.D = assemble(self.tgt, self.X, self.GE, mesh.elem_dof, cen, rad, lat.a,
                                  np.linalg.inv(lat.a), tab.data, tab.x0, tab.h,
                                  RU, RV, RW, DS, DW, eta, maxdepth)
        self.w = surface_weights(self.X, self.GE, mesh.elem_dof, mesh.N, RU, RV, RW)
        Dx, Dy = gradient_operator(mesh)
        self.zx, self.zy = Dx @ z, Dy @ z
        self.fac = np.sqrt(1 + self.zx**2 + self.zy**2)
        self._lu = None

    def _system(self):
        if self._lu is None:
            from scipy.linalg import lu_factor
            N = self.mesh.N
            A = np.zeros((N + 1, N + 1))
            A[:N, :N] = self.S
            A[:N, N] = 0.5
            A[N, :N] = self.w
            self._lu = lu_factor(A)
        return self._lu

    def _solve(self, rhs):
        from scipy.linalg import lu_solve
        N = self.mesh.N
        r = np.zeros((N + 1,) + rhs.shape[1:], rhs.dtype)
        r[:N] = rhs
        return lu_solve(self._system(), r)[:N]

    def dn_matrices(self):
        """(G(zeta), G(-zeta)) as N x N matrices acting on nodal values."""
        N = self.mesh.N
        D1 = self.D.sum(1)
        I = np.eye(N)
        low = self._solve((0.5 - D1)[:, None] * I + self.D)
        up = self._solve((0.5 + D1)[:, None] * I - self.D)
        return self.fac[:, None] * low, self.fac[:, None] * up

    def flux_integral(self, f):
        return self.w @ f
