"""Static hexagonal patterns: Newton in the C6v-symmetric sector and pseudo-arclength
continuation in eps.

Unknowns are one real amplitude per C6v orbit of reciprocal vectors (G = 0 excluded:
mass conservation, its equation carries the Lagrange multiplier). Inversion symmetry
pins the translation gauge, so the reduced Hessian is regular away from folds. The
reduced equations are the gradient of the reduced energy, r = B^T dF/dc, and the
Jacobian is B^T U'' B with U'' = diag L(|G|) + [multiplication by local_curv(zeta0)].
Theta = 0 (up hexagons, spikes at zeta > 0) and Theta = pi are both in this sector;
the branch is chosen by the sign of the initial guess.
"""

from dataclasses import dataclass, field

import numpy as np


@dataclass
class StaticState:
    cell: object
    model: object
    c: np.ndarray          # complex Fourier coefficients on cell.idx
    converged: bool = True
    info: dict = field(default_factory=dict)

    @property
    def eps(self):
        return self.model.eps

    @property
    def R(self):
        """First-star amplitude: zeta0 = sum_j 2R cos(G_j . x) + harmonics."""
        star = np.isclose(self.cell.Gnorm, self.cell.kp)
        return float(np.mean(self.c[star].real))

    def grid(self):
        return self.cell.to_grid(self.c).real

    def energy(self):
        z = self.grid()
        quad = 0.5 * np.sum(self.model.L(self.cell.Gnorm) * np.abs(self.c) ** 2)
        return quad + np.mean(self.model.local_energy(z))


class HexSolver:
    def __init__(self, cell, model):
        self.cell = cell
        self.model = model
        orbs = [o for o in cell.orbits() if cell.i0 not in o]
        self.orbits = orbs
        B = np.zeros((cell.K, len(orbs)))
        for j, o in enumerate(orbs):
            B[o, j] = 1.0
        self.B = B

    # ------------------------------------------------------------ residuals
    def coeffs(self, a):
        return self.B @ a

    def gradient(self, c, model):
        z = self.cell.to_grid(c).real
        g = model.L(self.cell.Gnorm) * c + self.cell.from_grid(model.local_grad(z))
        g[self.cell.i0] = 0.0
        return g

    def hessian(self, c, model):
        z = self.cell.to_grid(c).real
        H = self.cell.conv_matrix(model.local_curv(z))
        H[np.diag_indices_from(H)] += model.L(self.cell.Gnorm)
        return H

    def reduced(self, a, model):
        c = self.coeffs(a)
        r = (self.B.T @ self.gradient(c, model)).real
        J = (self.B.T @ self.hessian(c, model) @ self.B).real
        return r, J

    def r_eps(self, a, model):
        c = self.coeffs(a)
        return (self.B.T @ (model.dL_deps(self.cell.Gnorm) * c)).real

    # --------------------------------------------------------------- Newton
    def initial_guess(self, R):
        a = np.zeros(len(self.orbits))
        a[0] = R  # orbit 0 (after G = 0 removal) is the first star
        return a

    def solve(self, a0=None, R0=None, model=None, tol=1e-12, maxit=50):
        model = model or self.model
        if a0 is None:
            a0 = self.initial_guess(R0 if R0 is not None else model.hex_amplitude_guess())
        a = np.array(a0, float)
        for it in range(maxit):
            r, J = self.reduced(a, model)
            nr = np.linalg.norm(r)
            if nr < tol:
                return StaticState(self.cell, model, self.coeffs(a), True,
                                   {"iterations": it, "residual": nr})
            a = a - np.linalg.solve(J, r)
        r, _ = self.reduced(a, model)
        return StaticState(self.cell, model, self.coeffs(a), False,
                           {"iterations": maxit, "residual": np.linalg.norm(r)})

    # --------------------------------------------------------- continuation
    def continuation(self, state, ds=0.01, steps=200, eps_range=(-np.inf, np.inf),
                     direction=-1.0, tol=1e-11, maxit=30):
        """Pseudo-arclength continuation from a converged state.

        Returns a list of StaticState along the branch and the index list of folds
        (sign changes of d eps / ds). `direction` sets the initial sign of d eps.
        """
        a = (self.B.T @ state.c.real) / np.sum(self.B, axis=0)
        y = np.append(a, state.eps)
        n = len(a)

        def F(y):
            m = self.model.with_eps(y[-1])
            r, J = self.reduced(y[:-1], m)
            Je = self.r_eps(y[:-1], m)
            return r, np.hstack([J, Je[:, None]])

        r, Jx = F(y)
        t = _null_vector(Jx)
        if np.sign(t[-1]) != np.sign(direction):
            t = -t
        branch = [state]
        folds = []
        for _ in range(steps):
            yp = y + ds * t
            yk = yp.copy()
            ok = False
            for _ in range(maxit):
                r, Jx = F(yk)
                res = np.append(r, t @ (yk - yp))
                if np.linalg.norm(res) < tol:
                    ok = True
                    break
                A = np.vstack([Jx, t])
                yk = yk - np.linalg.solve(A, res)
            if not ok:
                ds *= 0.5
                if abs(ds) < 1e-8:
                    break
                continue
            _, Jx = F(yk)
            tn = _null_vector(Jx)
            if tn @ t < 0:
                tn = -tn
            if np.sign(tn[-1]) != np.sign(t[-1]):
                folds.append(len(branch))
            y, t = yk, tn
            m = self.model.with_eps(y[-1])
            branch.append(StaticState(self.cell, m, self.coeffs(y[:-1]), True, {}))
            if not (eps_range[0] <= y[-1] <= eps_range[1]):
                break
        return branch, folds


def _null_vector(A):
    _, _, Vt = np.linalg.svd(A)
    v = Vt[-1]
    return v / np.linalg.norm(v)


def stress_free_kp(model, nmax=6, kp0=None, R0=None, tol=1e-10, maxit=40):
    """Lattice wavenumber at which the static pattern carries no isotropic pre-stress:
    the minimum over kp of the energy per area F(kp) of the hexagon solution.
    Leading order: kp = argmin L = A_m / (2 sigma). Returns (kp, state)."""
    from .lattice import HexCell

    def F(kp, guess):
        cell = HexCell(nmax=nmax, kp=kp)
        st = HexSolver(cell, model).solve(R0=guess)
        return st.energy(), st

    kp = kp0 if kp0 is not None else 1.0 + model.eps
    R = R0 if R0 is not None else model.hex_amplitude_guess()
    h = 1e-3
    for _ in range(maxit):
        fm, _ = F(kp - h, R)
        f0, st = F(kp, R)
        fp, _ = F(kp + h, R)
        d1 = (fp - fm) / (2 * h)
        d2 = (fp - 2 * f0 + fm) / h**2
        step = -d1 / d2
        kp += step
        R = st.R
        if abs(step) < tol:
            break
        h = min(1e-3, max(abs(step), 1e-5))
    _, st = F(kp, R)
    return kp, st


def refine_fold(branch, fold_index, half_width=3):
    """Saddle-node location from a quadratic fit of eps(R) through the branch points
    around a detected fold. Returns (eps_sn, R_sn)."""
    lo = max(fold_index - half_width, 0)
    hi = min(fold_index + half_width + 1, len(branch))
    R = np.array([s.R for s in branch[lo:hi]])
    e = np.array([s.eps for s in branch[lo:hi]])
    a2, a1, a0 = np.polyfit(R, e, 2)
    R_sn = -a1 / (2 * a2)
    return a0 + a1 * R_sn + a2 * R_sn**2, R_sn
