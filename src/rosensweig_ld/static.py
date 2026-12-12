"""Static hexagonal patterns: Newton in the C6v-symmetric sector and pseudo-arclength
continuation in eps.

Unknowns are one real amplitude per C6v orbit of reciprocal vectors (G = 0 excluded:
mass conservation, its equation carries the Lagrange multiplier). Inversion symmetry
pins the translation gauge, so the reduced Hessian is regular away from folds. The
reduced equations are the gradient of the reduced energy, r = B^T dU/dc, and the
Jacobian is B^T U'' B (the model's exact Hessian at q = 0, see base.Model).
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
        return self.model.energy(self.cell, self.c)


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

    def reduced(self, a, model):
        c = self.coeffs(a)
        r = (self.B.T @ model.gradient(self.cell, c)).real
        HB = model.hessian_apply(self.cell, c, (0.0, 0.0), self.B.astype(complex))
        J = (self.B.T @ HB).real
        return r, 0.5 * (J + J.T)

    def r_eps(self, a, model):
        c = self.coeffs(a)
        return (self.B.T @ model.dgrad_deps(self.cell, c)).real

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
                     direction=-1.0, tol=1e-11, maxit=30, stop=None):
        """Pseudo-arclength continuation from a converged state.

        Returns a list of StaticState along the branch and the index list of folds
        (sign changes of d eps / ds). `direction` sets the initial sign of d eps;
        `stop(state) -> bool` ends the run (e.g. an amplitude limit of the model).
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
            if stop is not None and stop(branch[-1]):
                break
        return branch, folds


def _null_vector(A):
    _, _, Vt = np.linalg.svd(A)
    v = Vt[-1]
    return v / np.linalg.norm(v)


def stress_free_kp(model, nmax=6, kp0=None, R0=None, state=None, tol=1e-10, maxit=40, h=1e-3):
    """Lattice wavenumber at which the static pattern carries no isotropic pre-stress:
    the minimum over kp of the energy per area F(kp) of the hexagon solution.
    Leading order: kp = argmin L = A_m / (2 sigma). Warm start from R0 (first-star
    amplitude) or from a converged `state` (all orbit amplitudes). Returns (kp, state)."""
    from .lattice import HexCell

    over = 1.0
    if state is not None:
        nmax = state.cell.nmax
        over = state.cell.oversample
        kp = kp0 if kp0 is not None else state.cell.kp
        sol0 = HexSolver(state.cell, model)
        a = (sol0.B.T @ state.c.real) / np.sum(sol0.B, axis=0)
    else:
        kp = kp0 if kp0 is not None else 1.0 + model.eps
        R = R0 if R0 is not None else model.hex_amplitude_guess()
        a = None

    def F(kp, a):
        cell = HexCell(nmax=nmax, kp=kp, oversample=over)
        sol = HexSolver(cell, model)
        st = sol.solve(a0=a) if a is not None else sol.solve(R0=R)
        a_new = (sol.B.T @ st.c.real) / np.sum(sol.B, axis=0)
        return st.energy(), st, a_new

    for _ in range(maxit):
        fm, _, _ = F(kp - h, a)
        f0, st, a = F(kp, a)
        fp, _, _ = F(kp + h, a)
        step = -0.5 * h * (fp - fm) / (fp - 2 * f0 + fm)
        kp += step
        if abs(step) < tol:
            break
        h = min(h, max(abs(step), 1e-5))
    _, st, _ = F(kp, a)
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
