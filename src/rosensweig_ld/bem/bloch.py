"""Bloch (finite q) problem around a static BEM hexagon.

Perturbations dzeta = exp(i q.x) h(x) are carried by their periodic parts h (nodal values
on the full mesh, complex). Every linear operator acting on a tangent is replaced by its
Bloch version on periodic parts:

    d/dx -> d/dx + i q_x,     G(zeta) -> G_q(zeta)  (bem.dn.BEMSurfaceQ),
    P2 weak-form gradients Gx -> Gx + i q_x N  (test functions conjugated),

while products with the static (periodic) fields are unchanged. The linearisation is the
same as the analytic tangent of BEMHex.fields (continuum shape derivative of the DN maps,
dG[h] psi = -G(h w) - div(h V), with the discrete operators), so U''(q) is the Bloch
transform of that Jacobian. Then

    rho omega^2 h = G_q(zeta0) U''(q) h        (direct form, as bloch.py of the spectral code).

The continuum shape derivative differs from the exact derivative of the discrete residual by
the discretisation error: the Goldstone modes at q -> 0 are then off zero by that error, so
small-q acoustic speeds should be taken from `long_wave_speeds` (Hellmann-Feynman); finite-q
frequencies (zone boundary, optical branches) are what this module is for.
"""

import numpy as np
from scipy.linalg import lu_factor, lu_solve
from scipy.sparse import diags

from .dn import BEMSurface, BEMSurfaceQ
from .static import Dual, _z


def _lin2(d, Lv, Lt):
    """Apply Lv to the value and Lt to the tangent of a Dual."""
    return Dual(Lv(d.v), 0.0 if _z(d.t) else Lt(d.t))


def _msolve(lu, b):
    b = np.asarray(b)
    if np.iscomplexobj(b):
        return lu.solve(np.ascontiguousarray(b.real)) + 1j * lu.solve(np.ascontiguousarray(b.imag))
    return lu.solve(b)


class BEMBloch:
    """U''(q) and G_q at a converged static state y = (u, lam) of `model` (BEMHex) at kp.
    q in physical units (the lattice has reciprocal vectors kp b_i of the unit mesh)."""

    def __init__(self, model, y, kp, q, gold=None):
        if model.stab:
            raise NotImplementedError("Bloch form of the grid-mode stabilisation")
        if model.tension_kind != "fe":
            raise NotImplementedError("Bloch tension implemented for tension='fe'")
        self.model, self.kp = model, float(kp)
        self.q = np.asarray(q, float)
        u = y[:-1]
        self.ops = ops = model._ops(u, kp)
        mesh = model.mesh
        self.N = mesh.N
        D1 = model.E @ ops["surf"].D1
        sq = BEMSurfaceQ(mesh, kp * ops["z"], self.q / kp, D1, **model.bem_kw)
        self.Glq, self.Guq = sq.dn_matrices()        # unit mesh; physical = kp *
        kpq = self.kp
        qx, qy = self.q
        Dx, Dy = model.Dx, model.Dy
        self.dxq = lambda f: kpq * (Dx @ f) + 1j * qx * f
        self.dyq = lambda f: kpq * (Dy @ f) + 1j * qy * f
        if gold is not None:            # Goldstone correction of the same state (goldstone())
            self._gold = gold

    # Bloch DN on tangents
    def _Gq(self, sign):
        M = self.Glq if sign > 0 else self.Guq
        return lambda f: self.kp * (M @ f)

    def _dn(self, sign, zeta, psi):
        ops = self.ops
        Gf = ops["Glf"] if sign > 0 else ops["Guf"]
        Gq = self._Gq(sign)
        zv = sign * zeta.v
        gv = Gf(psi.v)
        t = 0.0 if _z(psi.t) else Gq(psi.t)
        if not _z(zeta.t):
            zx, zy = ops["dx"](zv), ops["dy"](zv)
            px, py = ops["dx"](psi.v), ops["dy"](psi.v)
            w = (gv + zx * px + zy * py) / (1 + zx**2 + zy**2)
            Vx, Vy = px - w * zx, py - w * zy
            h = sign * zeta.t
            t = t - Gq(w[:, None] * h) - self.dxq(Vx[:, None] * h) - self.dyq(Vy[:, None] * h)
        return Dual(gv, t)

    def _tension(self, zeta):
        fe, kp = self.model.fe, self.kp
        qx, qy = self.q / kp                          # mesh coordinates X = kp x
        Gxq = fe["Gx"] + 1j * qx * fe["Nm"]
        Gyq = fe["Gy"] + 1j * qy * fe["Nm"]
        GxqH = Gxq.conj().T.tocsr()
        GyqH = Gyq.conj().T.tocsr()
        zx = _lin2(zeta, lambda f: fe["Gx"] @ f, lambda f: Gxq @ f)
        zy = _lin2(zeta, lambda f: fe["Gy"] @ f, lambda f: Gyq @ f)
        si = (1.0 + kp**2 * (zx * zx + zy * zy)).sqrt()
        fx, fy = zx / si * fe["w"], zy / si * fe["w"]
        r = (_lin2(fx, lambda g: fe["GxT"] @ g, lambda g: GxqH @ g)
             + _lin2(fy, lambda g: fe["GyT"] @ g, lambda g: GyqH @ g))
        return r.lin(lambda g: kp**2 * _msolve(fe["Mlu"], g))

    def _traction(self, zeta, xi):
        ops, m = self.ops, self.model
        gxi = self._dn(1, zeta, xi)
        zx = _lin2(zeta, ops["dx"], self.dxq)
        zy = _lin2(zeta, ops["dy"], self.dyq)
        xx = _lin2(xi, ops["dx"], self.dxq)
        xy = _lin2(xi, ops["dy"], self.dyq)
        s2 = 1.0 + zx * zx + zy * zy
        pz = (gxi + zx * xx + zy * xy) / s2
        px, py = xx - pz * zx, xy - pz * zy
        Hz = m.H_i - pz
        HN = (zx * px + zy * py) + Hz
        H2 = px * px + py * py + Hz * Hz
        Hn2 = HN * HN / s2
        return 0.5 * (m.mu - 1.0) * (m.mu * Hn2 + (H2 - Hn2))

    def hessian(self, V=None, corrected=None):
        """U''(q) applied to the columns of V (N x B periodic parts; default identity).
        corrected: apply the Goldstone correction (default: if goldstone() was called)."""
        if corrected is None:
            corrected = hasattr(self, "_gold")
        H = self._hessian(V)
        if corrected:
            Rg, P = self.goldstone()
            Vm = np.eye(self.N) if V is None else np.asarray(V, complex)
            H = H - Rg @ (P @ Vm)
        return H

    def goldstone(self):
        """Rank-2 correction that makes the translations t = d zeta0/dx, d zeta0/dy exact
        null vectors of U''(0): C = R (T^H T)^-1 T^H with R = U''_0 T from the q = 0
        linearisation on the full mesh (the discrete problem is not translation invariant,
        so R ~ discretisation error). Applied to the periodic parts at every q (the acoustic
        modes are exp(i q.x) times ~ t). Returns (R, (T^H T)^-1 T^H)."""
        if hasattr(self, "_gold"):
            return self._gold
        m, ops, kp = self.model, self.ops, self.kp
        z = ops["z"]
        T = np.c_[kp * (m.Dx @ z), kp * (m.Dy @ z)].astype(complex)
        s0 = BEMSurface(m.mesh, kp * z, sym=False, **m.bem_kw)
        Gl0, Gu0 = s0.dn_matrices()
        save = (self.Glq, self.Guq, self.q, self.dxq, self.dyq)
        Dx, Dy = m.Dx, m.Dy
        self.Glq, self.Guq, self.q = Gl0, Gu0, np.zeros(2)
        self.dxq = lambda f: kp * (Dx @ f)
        self.dyq = lambda f: kp * (Dy @ f)
        self._q0 = True
        try:
            R = self._hessian(T)
        finally:
            self.Glq, self.Guq, self.q, self.dxq, self.dyq = save
            self._q0 = False
        P = np.linalg.solve(T.conj().T @ T, T.conj().T)
        self._gold = (R, P)
        self.gold_residual = np.linalg.norm(R, axis=0) / np.linalg.norm(T, axis=0)
        return self._gold

    def _hessian(self, V=None, block=512):
        """U''(q) V, assembled in column blocks (the Dual temporaries are N x block)."""
        N = self.N
        if V is None:
            H = np.empty((N, N), complex)
            for j in range(0, N, block):
                E = np.zeros((N, min(block, N - j)), complex)
                E[j + np.arange(E.shape[1]), np.arange(E.shape[1])] = 1.0
                H[:, j:j + E.shape[1]] = self._hessian_cols(E)
            return H
        V = np.asarray(V, complex)
        if V.shape[1] > block:
            return np.hstack([self._hessian_cols(V[:, j:j + block]) for j in range(0, V.shape[1], block)])
        return self._hessian_cols(V)

    def _hessian_cols(self, V):
        m, ops, kp = self.model, self.ops, self.kp
        N = self.N
        zeta = Dual(ops["z"], V)
        # static magnetic potential (value), then its Bloch tangent
        rhs = m.Dh * (ops["Gu"] @ ops["z"][m.rep])
        xi_v = m.E @ m._xi_solve(ops, rhs)
        xi = Dual(xi_v, 0.0)
        res = self.mu_res(zeta, xi)
        A = m.mu * self.Glq + self.Guq
        if getattr(self, "_q0", False):
            # q = 0: A annihilates constants; zero-mean xi tangent (bordered, mass weights)
            B = np.zeros((N + 1, N + 1), complex)
            B[:N, :N] = A
            B[:N, N] = 1.0
            B[N, :N] = m.wm
            r = np.zeros((N + 1, res.t.shape[1]), complex)
            r[:N] = res.t
            dxi = -np.linalg.solve(B, r)[:N] / kp
        else:
            if getattr(self, "_Alu", None) is None:
                self._Alu = lu_factor(A)
            dxi = -lu_solve(self._Alu, res.t) / kp
        xi = Dual(xi_v, dxi)
        f = self._traction(zeta, xi)
        ten = self._tension(zeta)
        g = zeta + ten - f
        return g.t

    def mu_res(self, zeta, xi):
        m = self.model
        return m.mu * self._dn(1, zeta, xi) + self._dn(-1, zeta, xi - m.Dh * zeta)

    def mobility(self):
        """G_q(zeta0) (physical units) on periodic parts."""
        return self.kp * self.Glq

    def eigs(self, rho=1.0, both=False):
        """omega^2 (ascending real parts) and eigenvectors (periodic parts) of G_q U''(q)
        (Goldstone-corrected if goldstone() was called or `gold` given). both=True: also the
        uncorrected spectrum, as ((w2, X), (w2_raw, X_raw))."""
        H = self._hessian()
        G = self.mobility()

        def solve(Hm):
            w2, X = np.linalg.eig(G @ Hm / rho)
            o = np.argsort(w2.real)
            return w2[o], X[:, o]

        if not hasattr(self, "_gold"):
            return (solve(H), solve(H)) if both else solve(H)
        Rg, P = self._gold
        Hc = H - Rg @ P
        return (solve(Hc), solve(H)) if both else solve(Hc)
