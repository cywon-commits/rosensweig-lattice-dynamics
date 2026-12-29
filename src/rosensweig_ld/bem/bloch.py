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
from scipy.sparse import diags

from .dn import BEMSurfaceQ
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

    def __init__(self, model, y, kp, q):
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

    def hessian(self, V=None):
        """U''(q) applied to the columns of V (N x B periodic parts; default identity)."""
        m, ops, kp = self.model, self.ops, self.kp
        N = self.N
        V = np.eye(N, dtype=complex) if V is None else np.asarray(V, complex)
        zeta = Dual(ops["z"], V)
        # static magnetic potential (value), then its Bloch tangent
        rhs = m.Dh * (ops["Gu"] @ ops["z"][m.rep])
        xi_v = m.E @ m._xi_solve(ops, rhs)
        xi = Dual(xi_v, 0.0)
        res = self.mu_res(zeta, xi)
        A = m.mu * self.Glq + self.Guq
        dxi = -np.linalg.solve(A, res.t) / kp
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

    def eigs(self, rho=1.0):
        """omega^2 (ascending real parts) and eigenvectors (periodic parts) of G_q U''(q)."""
        H = self.hessian()
        w2, X = np.linalg.eig(self.mobility() @ H / rho)
        o = np.argsort(w2.real)
        return w2[o], X[:, o]
