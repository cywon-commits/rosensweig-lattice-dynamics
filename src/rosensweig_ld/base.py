"""Interface shared by the energy models (toy, DN).

A model is a point eps on a family of energies U[zeta; eps] with a mobility operator
G(zeta). On a cell it supplies, for Fourier coefficients c of a periodic zeta0:

    gradient(cell, c)            dU/dzeta on the basis (G = 0 entry set to 0: mass constraint)
    hessian_apply(cell, c, q, V) U''[zeta0] applied to Bloch functions exp(iq.x) sum_G V_G exp(iG.x),
                                 columns of V (K x B) -> K x B
    mobility(cell, c, q)         G(zeta0) on Bloch functions at q, K x K
    dgrad_deps(cell, c)          d(gradient)/d eps
    L(k), G0(k)                  flat-surface stiffness and mobility symbols
"""

import numpy as np


class Model:
    eps = 0.0

    def with_eps(self, eps):
        raise NotImplementedError

    def hessian(self, cell, c, q=(0.0, 0.0)):
        return self.hessian_apply(cell, c, q, np.eye(cell.K))

    def energy(self, cell, c, nquad=8):
        """Energy per area relative to the flat surface, by the line integral
        U = int_0^1 <c, gradient(s c)> ds (Gauss-Legendre)."""
        x, w = np.polynomial.legendre.leggauss(nquad)
        s = 0.5 * (x + 1)
        w = 0.5 * w
        return float(sum(wi * np.vdot(c, self.gradient(cell, si * c)).real
                         for si, wi in zip(s, w)))
