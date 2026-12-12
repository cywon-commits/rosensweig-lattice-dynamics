"""Conservative toy model (plan, stage 3, item 1).

    rho d_t^2 zeta = -G0 dF/dzeta,  F = < 1/2 zeta L zeta - (gamma/3) zeta^3 + (g4/4) zeta^4 >,

with L(k) = rho g + sigma k^2 - A_m |k| the flat-surface stiffness of the full problem and
G0 = |k| the deep-water mobility. The local cubic/quartic terms stand in for the magnetic
vertex: the reduction (I-1)-(I-3) does not depend on them. Units rho = g = sigma = 1.

The nonlinearity is pointwise (local_grad, local_curv, local_energy), so U'' on Bloch
functions is diag L(|q+G|) plus a convolution, and the mobility is diag G0(|q+G|).
Interface: see base.Model.
"""

import numpy as np

from .base import Model
from .model import RHO, L as L_flat


class ToyModel(Model):
    def __init__(self, eps=0.0, gamma=0.1, g4=1.0):
        self.eps = float(eps)
        self.gamma = float(gamma)
        self.g4 = float(g4)

    def with_eps(self, eps):
        return ToyModel(eps, self.gamma, self.g4)

    def L(self, k):
        return L_flat(k, self.eps)

    def dL_deps(self, k):
        return -2.0 * np.abs(k)

    def G0(self, k):
        return np.abs(k)

    # --------------------------------------------------------- Model interface
    def gradient(self, cell, c):
        z = cell.to_grid(c).real
        g = self.L(cell.Gnorm) * c + cell.from_grid(self.local_grad(z))
        g[cell.i0] = 0.0
        return g

    def hessian_apply(self, cell, c, q, V):
        kq = np.linalg.norm(cell.G + np.asarray(q, float), axis=1)
        H = cell.conv_matrix(self.local_curv(cell.to_grid(c).real))
        H[np.diag_indices_from(H)] += self.L(kq)
        return H @ V

    def mobility(self, cell, c, q):
        return np.diag(self.G0(np.linalg.norm(cell.G + np.asarray(q, float), axis=1))).astype(complex)

    def dgrad_deps(self, cell, c):
        return self.dL_deps(cell.Gnorm) * c

    def energy(self, cell, c):
        quad = 0.5 * np.sum(self.L(cell.Gnorm) * np.abs(c) ** 2)
        return quad + np.mean(self.local_energy(cell.to_grid(c).real))

    def local_grad(self, z):
        return -self.gamma * z**2 + self.g4 * z**3

    def local_curv(self, z):
        return -2.0 * self.gamma * z + 3.0 * self.g4 * z**2

    def local_energy(self, z):
        return -self.gamma / 3.0 * z**3 + self.g4 / 4.0 * z**4

    # leading-order (single-star) amplitude-equation predictions, kp = kc = 1
    def hex_amplitude_guess(self):
        """Upper-branch R from F = -6 eps R^2 - 4 gamma R^3 + (90/4) g4 R^4 (zeta = sum 2R cos)."""
        disc = 144 * self.gamma**2 + 4 * 90 * self.g4 * 12 * self.eps
        if disc < 0:
            disc = 0.0
        return (12 * self.gamma + np.sqrt(disc)) / (180 * self.g4)

    def eps_saddle_node_guess(self):
        return -self.gamma**2 / (30.0 * self.g4)

    def omega2_B_prediction(self, R, kp=1.0):
        """Triad-phase mode: K = 4 gamma R^3 (from F3 = -4 gamma R^3 cos Theta),
        I = 2 rho R^2 / (3 G0(kp)) => omega_B^2 = 6 gamma G0(kp) R / rho."""
        return 6.0 * self.gamma * self.G0(kp) * R / RHO
