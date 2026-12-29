"""Static hexagons of the deep ferrofluid layer on the boundary-element mesh.

Same physics and units as `rosensweig_ld.dn` (rho = g = sigma = 1, A_m = 2 (1 + eps)):

    U'[zeta] = zeta - div( grad zeta / sqrt(1 + |grad zeta|^2) ) - f[zeta] + lambda = 0,
    int zeta dx dy = 0,

with the normal magnetic traction f = (mu - 1)/2 (mu H_n^2 + H_t^2) on the fluid side,
from the transmission problem [mu G(zeta) + G(-zeta)] xi = (H_i - H_o) G(-zeta) zeta.

Discretisation: nodal values on a C6v-symmetric `HexMesh` built at kp = 1; a lattice of
wavenumber kp is its image under x -> x / kp. With Z = kp zeta the BEM operators of the
unit mesh give G_kp(zeta) = kp G_1(Z) and horizontal derivatives kp D_1. Only
C6v-invariant states are treated: unknowns are the values at the orbit representatives.

Jacobian: carried with `Dual` = (value: N-vector, tangent: N x M matrix of directions
along the M invariant basis functions); the zeta-derivative of the DN operators is the
continuum shape derivative dG(zeta)[h] psi = -G(h w) - div(h V) (Lannes), evaluated with
the discrete operators. It differs from the exact derivative of the discrete residual by
the discretisation error, so Newton converges linearly (fast) to the discrete solution.
"""

import numpy as np

from .dn import BEMSurface
from .mesh import (HexMesh, c6v_orbits, gradient_operator, hessian_operator, mass_weights,
                   fit_defect_operator, fe_operators)


def _z(t):
    return np.ndim(t) == 0


def _sc(t, v):
    """Tangent t (0 or N x M) scaled by the value v (N-vector or scalar)."""
    if _z(t):
        return 0.0
    return t * (v[:, None] if np.ndim(v) else v)


class Dual:
    """(value N-vector, tangent N x M or scalar 0)."""
    __array_priority__ = 100

    def __init__(self, v, t=0.0):
        self.v = v
        self.t = t

    @staticmethod
    def _p(o):
        return (o.v, o.t) if isinstance(o, Dual) else (o, 0.0)

    def __add__(self, o):
        v, t = self._p(o)
        return Dual(self.v + v, self.t + t)

    __radd__ = __add__

    def __sub__(self, o):
        v, t = self._p(o)
        return Dual(self.v - v, self.t - t)

    def __rsub__(self, o):
        v, t = self._p(o)
        return Dual(v - self.v, t - self.t)

    def __neg__(self):
        return Dual(-self.v, -self.t)

    def __mul__(self, o):
        v, t = self._p(o)
        return Dual(self.v * v, _sc(self.t, v) + _sc(t, self.v))

    __rmul__ = __mul__

    def __truediv__(self, o):
        v, t = self._p(o)
        q = self.v / v
        return Dual(q, _sc(self.t, 1.0 / v) - _sc(t, q / v))

    def sqrt(self):
        s = np.sqrt(self.v)
        return Dual(s, _sc(self.t, 0.5 / s))

    def lin(self, L):
        """Apply a linear operator L (callable on N-vectors and N x M matrices)."""
        return Dual(L(self.v), 0.0 if _z(self.t) else L(self.t))


def _fd_jvp(Ffun, x, v, F0=None, h=None):
    F0 = Ffun(x) if F0 is None else F0
    nv = np.linalg.norm(v)
    if nv == 0:
        return np.zeros_like(F0)
    # small: for sharp tips the residual is strongly nonlinear on the grid scale, and a
    # perturbation of 1e-6 (1 + |x|) already leaves the linear range there
    h = h or 1e-8 * (1 + np.linalg.norm(x)) / nv
    return (Ffun(x + h * v) - F0) / h


def _backtrack(Ffun, x, dx, F0, amin=1.0 / 64):
    """x - a dx with the largest a in 1, 1/2, ... giving a sufficient decrease of the
    2-norm of F (F0: residual at x); a = amin if none does."""
    n0 = np.linalg.norm(F0)
    a = 1.0
    while a >= amin:
        xn = x - a * dx
        try:
            if np.linalg.norm(Ffun(xn)) < (1 - 1e-4 * a) * n0:
                return xn, a
        except (ValueError, np.linalg.LinAlgError):
            pass
        a *= 0.5
    return x - amin * dx, amin


def _nk_step(Ffun, x, F, J, rtol=1e-4, maxk=30, F0=None):
    """Solve J_fd s = F: right-preconditioned GMRES (modified Gram-Schmidt) on the
    finite-difference Jacobian J_fd of Ffun at x (F0 = Ffun(x), default F: the Newton
    step), preconditioner J (approximate Jacobian)."""
    from scipy.linalg import lu_factor, lu_solve
    F0 = F if F0 is None else F0
    lu = lu_factor(J)
    x0 = lu_solve(lu, F)
    r0 = F - _fd_jvp(Ffun, x, x0, F0)
    beta = np.linalg.norm(r0)
    nF = np.linalg.norm(F)
    if beta < rtol * nF:
        return x0, 0
    V = [r0 / beta]
    H = np.zeros((maxk + 1, maxk))
    Z = []
    for k in range(maxk):
        z = lu_solve(lu, V[k])
        Z.append(z)
        w = _fd_jvp(Ffun, x, z, F0)
        for i in range(k + 1):
            H[i, k] = w @ V[i]
            w = w - H[i, k] * V[i]
        H[k + 1, k] = np.linalg.norm(w)
        e1 = np.zeros(k + 2)
        e1[0] = beta
        c = np.linalg.lstsq(H[:k + 2, :k + 1], e1, rcond=None)[0]
        res = np.linalg.norm(H[:k + 2, :k + 1] @ c - e1)
        if res < rtol * nF or H[k + 1, k] < 1e-14:
            break
        V.append(w / H[k + 1, k])
    return x0 + np.array(Z).T @ c, k + 1


class BEMHex:
    """Static C6v hexagons on the BEM mesh for a given mu, eps, kp."""

    def __init__(self, mesh=None, mu=2.0, eps=0.0, n=12, p=1.4, stab=0.0, tension="fe", **bem_kw):
        self.mesh = mesh if mesh is not None else HexMesh(n, p)
        assert abs(self.mesh.lat.kp - 1.0) < 1e-14, "build the mesh at kp = 1"
        self.mu = float(mu)
        self.bem_kw = bem_kw
        self.set_eps(eps)
        o = c6v_orbits(self.mesh)
        self.E, self.rep = o["E"], o["rep"]
        self.N, self.M = self.E.shape
        Dx, Dy = gradient_operator(self.mesh)
        self.Dx, self.Dy = Dx.tocsr(), Dy.tocsr()
        self.Dxx, self.Dxy, self.Dyy = (D.tocsr() for D in hessian_operator(self.mesh))
        # grid-mode stabilisation: energy (stab/2) sum_d (L zeta)_d^2 / h_d^2 (sigma = 1), i.e.
        # the residual term stab L^T diag(1/h^2) L zeta; O(h^3) on smooth surfaces
        L, hs = fit_defect_operator(self.mesh)
        from scipy.sparse import diags
        self.stab = stab
        self.Kstab = (stab * (L.T @ diags(1.0 / hs**2) @ L)).tocsr()
        # tension "fe": L2 projection of the P2 weak form (full grid-scale stiffness);
        # "ls": compact least-squares second derivatives (O(h^3) pointwise, but soft at the
        # grid scale: patch fits attenuate short waves, so tip-localised grid modes are
        # under-stabilised where the magnetic traction is strong)
        self.tension_kind = tension
        self.fe = fe_operators(self.mesh) if tension == "fe" else None
        self.wm = mass_weights(self.mesh)           # int f dx dy at kp = 1
        self.wmE = self.wm @ self.E

    def set_eps(self, eps):
        self.eps = float(eps)
        self.A_m = 2.0 * (1.0 + self.eps)
        mu = self.mu
        self.H_i = np.sqrt(self.A_m * (mu + 1) / (mu * (mu - 1) ** 2))
        self.Dh = self.H_i * (1.0 - mu)             # H_i - H_o

    # ----------------------------------------------------------- helpers
    def zeta_full(self, u):
        return self.E @ u

    def R(self, u, kp):
        """First-star amplitude: (1/A) int zeta cos(G_1 . x) dx dy."""
        z = self.E @ u
        b1 = np.array([1.0, 0.0])
        return float(self.wm @ (z * np.cos(self.mesh.xy @ b1)) / self.mesh.lat.area)

    def from_fourier(self, cell, c):
        """Orbit values of sum_G c_G exp(iG.x) for a HexCell of wavenumber cell.kp."""
        xy = self.mesh.xy[self.rep] / cell.kp
        return (np.exp(1j * xy @ cell.G.T) @ c).real

    # ------------------------------------------------------- operators
    def _ops(self, u, kp):
        z = self.E @ u
        surf = BEMSurface(self.mesh, kp * z, sym=True, **self.bem_kw)
        Gl, Gu = surf.dn_matrices()
        E, rep = self.E, self.rep
        Dx, Dy = self.Dx, self.Dy

        def red(f):
            return f[rep] if f.ndim == 1 else f[rep, :]

        def G(Mx):
            return lambda f: kp * (E @ (Mx @ red(f)))

        def d(D, s=kp):
            return lambda f: s * (D @ f)

        return dict(z=z, surf=surf, Gl=Gl, Gu=Gu, Glf=G(Gl), Guf=G(Gu), dx=d(Dx), dy=d(Dy),
                    dxx=d(self.Dxx, kp**2), dxy=d(self.Dxy, kp**2), dyy=d(self.Dyy, kp**2))

    @staticmethod
    def _dn(ops, sign, zeta, psi):
        """G(sign zeta) psi as a Dual (shape derivative for the zeta tangent)."""
        Gf = ops["Glf"] if sign > 0 else ops["Guf"]
        zv = sign * zeta.v
        gv = Gf(psi.v)
        t = 0.0 if _z(psi.t) else Gf(psi.t)
        if not _z(zeta.t):
            zx, zy = ops["dx"](zv), ops["dy"](zv)
            px, py = ops["dx"](psi.v), ops["dy"](psi.v)
            w = (gv + zx * px + zy * py) / (1 + zx**2 + zy**2)
            Vx, Vy = px - w * zx, py - w * zy
            h = sign * zeta.t
            t = t - Gf(w[:, None] * h) - ops["dx"](Vx[:, None] * h) - ops["dy"](Vy[:, None] * h)
        return Dual(gv, t)

    def _xi_solve(self, ops, rhs):
        """[mu Gl + Gu] xi = rhs on invariant functions, xi with zero mean (bordered)."""
        A = self.mu * ops["Gl"] + ops["Gu"]
        M = self.M
        B = np.zeros((M + 1, M + 1))
        B[:M, :M] = A
        B[:M, M] = 1.0
        B[M, :M] = self.wmE
        r = np.zeros((M + 1,) + rhs.shape[1:])
        r[:M] = rhs
        return np.linalg.solve(B, r)[:M]

    def fields(self, u, kp, ops=None, tangent=True):
        """Residual parts as Duals over invariant directions: (zeta, xi, f, tension)."""
        ops = ops or self._ops(u, kp)
        E, rep = self.E, self.rep
        zeta = Dual(ops["z"], E if tangent else 0.0)
        # magnetostatics; value: (mu Gl + Gu) xi = Dh Gu zeta (Gl, Gu here: unit-mesh, /kp)
        rhs = self.Dh * (ops["Gu"] @ ops["z"][rep])
        xi_v = E @ self._xi_solve(ops, rhs)
        xi = Dual(xi_v, 0.0)
        if tangent:
            res = (self.mu * self._dn(ops, 1, zeta, xi)
                   + self._dn(ops, -1, zeta, xi - self.Dh * zeta))
            dxi = -self._xi_solve(ops, res.t[rep, :] / kp)
            xi = Dual(xi_v, E @ dxi)
        f = self.traction(ops, zeta, xi)
        return zeta, xi, f, self.tension(zeta, kp, ops)

    def tension(self, zeta, kp, ops):
        """-div(grad zeta / s), s = sqrt(1 + |grad zeta|^2), as a Dual (physical units)."""
        if self.tension_kind == "fe":
            fe = self.fe
            # mesh coordinates X = kp x: grad = kp grad_X; weak form int grad_X phi . grad_X z / s
            zx = zeta.lin(lambda f: fe["Gx"] @ f)
            zy = zeta.lin(lambda f: fe["Gy"] @ f)
            si = (1.0 + kp**2 * (zx * zx + zy * zy)).sqrt()
            qx, qy = zx / si * fe["w"], zy / si * fe["w"]
            r = qx.lin(lambda g: fe["GxT"] @ g) + qy.lin(lambda g: fe["GyT"] @ g)
            ten = r.lin(lambda g: kp**2 * fe["Mlu"].solve(np.asarray(g)))
        else:
            zx, zy = zeta.lin(ops["dx"]), zeta.lin(ops["dy"])
            zxx, zxy, zyy = zeta.lin(ops["dxx"]), zeta.lin(ops["dxy"]), zeta.lin(ops["dyy"])
            s2 = 1.0 + zx * zx + zy * zy
            # -div(grad z / s) = -[(1 + zy^2) zxx - 2 zx zy zxy + (1 + zx^2) zyy] / s^3
            num = (1.0 + zy * zy) * zxx - 2.0 * zx * zy * zxy + (1.0 + zx * zx) * zyy
            ten = -(num / (s2 * s2.sqrt()))
        if self.stab:
            ten = ten + zeta.lin(lambda f: kp**2 * (self.Kstab @ f))
        return ten

    def traction(self, ops, zeta, xi):
        gxi = self._dn(ops, 1, zeta, xi)
        zx, zy = zeta.lin(ops["dx"]), zeta.lin(ops["dy"])
        xx, xy = xi.lin(ops["dx"]), xi.lin(ops["dy"])
        s2 = 1.0 + zx * zx + zy * zy
        pz = (gxi + zx * xx + zy * xy) / s2
        px, py = xx - pz * zx, xy - pz * zy
        Hz = self.H_i - pz
        HN = (zx * px + zy * py) + Hz
        H2 = px * px + py * py + Hz * Hz
        Hn2 = HN * HN / s2
        return 0.5 * (self.mu - 1.0) * (self.mu * Hn2 + (H2 - Hn2))

    def residual(self, y, kp, tangent=True):
        """y = (u, lam). Returns F (M + 1) and, with tangent, J (M+1 x M+1) and dF/deps."""
        u, lam = y[:-1], y[-1]
        zeta, xi, f, ten = self.fields(u, kp, tangent=tangent)
        g = zeta + ten - f
        rep = self.rep
        F = np.r_[g.v[rep] + lam, self.wmE @ u / kp**2]
        if not tangent:
            return F
        M = self.M
        J = np.zeros((M + 1, M + 1))
        J[:M, :M] = g.t[rep, :]
        J[:M, M] = 1.0
        J[M, :M] = self.wmE / kp**2
        Feps = np.r_[-f.v[rep] / (1.0 + self.eps), 0.0]
        return F, J, Feps

    def residual_eps(self, y, kp):
        """(F, dF/deps) without the shape tangent."""
        u, lam = y[:-1], y[-1]
        zeta, xi, f, ten = self.fields(u, kp, tangent=False)
        g = zeta.v + ten.v - f.v
        rep = self.rep
        F = np.r_[g[rep] + lam, self.wmE @ u / kp**2]
        return F, np.r_[-f.v[rep] / (1.0 + self.eps), 0.0]

    def fd_jacobian(self, y, kp, F0=None, h=1e-6):
        """Jacobian of the discrete residual by finite differences (M residual evaluations;
        the lam column and the mass row are exact)."""
        M = self.M
        F0 = self.residual(y, kp, tangent=False) if F0 is None else F0
        J = np.zeros((M + 1, M + 1))
        for j in range(M):
            yy = y.copy()
            yy[j] += h
            J[:, j] = (self.residual(yy, kp, tangent=False) - F0) / h
        J[:M, M] = 1.0
        J[M, :M] = self.wmE / kp**2
        return J

    # ------------------------------------------------------------ Newton
    def jvp(self, y, kp, v, F0=None, h=None):
        """Directional derivative of the discrete residual by a one-sided difference."""
        return _fd_jvp(lambda x: self.residual(x, kp, tangent=False), y, v, F0, h)

    def newton_step(self, y, kp, F=None, J=None, rtol=1e-4, maxk=30):
        """Newton step from right-preconditioned GMRES on the exact (finite-difference)
        Jacobian, preconditioned by the shape-derivative Jacobian J."""
        if J is None:
            F, J, _ = self.residual(y, kp)
        return _nk_step(lambda x: self.residual(x, kp, tangent=False), y, F, J, rtol, maxk)

    def solve(self, u0, kp, lam0=0.0, tol=1e-8, maxit=30, verbose=False, maxk=None):
        maxk = maxk or getattr(self, "gmres_maxk", 30)
        y = np.r_[u0, lam0]
        hist = []
        for it in range(maxit):
            F, J, _ = self.residual(y, kp)
            nr = np.abs(F).max()
            hist.append(nr)
            if nr < tol:
                return y, True, hist
            dy, nk = self.newton_step(y, kp, F, J, rtol=1e-3, maxk=maxk)
            y, a = _backtrack(lambda x: self.residual(x, kp, tangent=False), y, dy, F)
            if verbose:
                print(f"  newton {it}: |F| {nr:.2e}  gmres {nk}  step {a:g}", flush=True)
        return y, False, hist

    def dy_dkp(self, y, kp, h=1e-6):
        """Tangent of the solution along kp: J dy = -dF/dkp (finite-difference Jacobian)."""
        F0, J, _ = self.residual(y, kp)
        Fk = (self.residual(y, kp + h, tangent=False) - F0) / h
        s, _ = _nk_step(lambda x: self.residual(x, kp, tangent=False), y, Fk, J, 1e-4, 40, F0=F0)
        return -s

    # ----------------------------------------------------- continuation
    def _aug(self, x, kp, x0, t, tangent=True):
        """Pseudo-arclength system in x = (u, lam, eps): F(y; eps) = 0, t.(x - x0) = 0."""
        self.set_eps(x[-1])
        if not tangent:
            return np.r_[self.residual(x[:-1], kp, tangent=False), t @ (x - x0)]
        F, J, Fe = self.residual(x[:-1], kp)
        n = len(x)
        Ja = np.zeros((n, n))
        Ja[:-1, :-1] = J
        Ja[:-1, -1] = Fe
        Ja[-1] = t
        return np.r_[F, t @ (x - x0)], Ja

    def continuation(self, y0, eps0, kp, ds=0.02, steps=50, direction=1, eps_range=(-1, 1),
                     tol=1e-7, verbose=True, stop=None, precond="fd", refresh=25, save=None):
        """Pseudo-arclength continuation of the hexagon branch in eps at fixed kp.
        Arclength metric: |du|^2 / M (rms nodal height) + deps^2 (lam excluded).
        Newton-Krylov on the augmented system; preconditioner: the finite-difference
        Jacobian (precond="fd", recomputed when GMRES needs more than `refresh`
        iterations) or the shape-derivative Jacobian ("lannes").
        Returns a list of (eps, y) and the indices where eps(s) turns (folds)."""
        M = self.M
        w = np.r_[np.ones(M) / M, 0.0, 1.0]           # metric weights on (u, lam, eps)
        x = np.r_[y0, eps0]
        self.set_eps(eps0)
        Jc = self.fd_jacobian(y0, kp) if precond == "fd" else self.residual(y0, kp)[1]
        _, Fe = self.residual_eps(y0, kp)
        t = np.r_[-np.linalg.solve(Jc, Fe), 1.0] * direction
        t /= np.sqrt(np.sum(w * t * t))
        out, folds = [(eps0, y0.copy())], []
        nfd = 1

        def aug_F(z, x0, tw):
            self.set_eps(z[-1])
            return np.r_[self.residual(z[:-1], kp, tangent=False), tw @ (z - x0)]

        for k in range(steps):
            h = ds
            for attempt in range(6):
                x0 = x + h * t
                tw = w * t
                xx = x0.copy()
                ok = False
                for it in range(12):
                    self.set_eps(xx[-1])
                    F, Fe = self.residual_eps(xx[:-1], kp)
                    G = np.r_[F, tw @ (xx - x0)]
                    if verbose > 1:
                        print(f"    newton {it}: |G| {np.abs(G).max():.2e}", flush=True)
                    if np.abs(G).max() < tol:
                        ok = True
                        break
                    if precond != "fd":
                        Jc = self.residual(xx[:-1], kp)[1]
                    n = M + 2
                    Ja = np.zeros((n, n))
                    Ja[:-1, :-1] = Jc
                    Ja[:-1, -1] = Fe
                    Ja[-1] = tw
                    step, nk = _nk_step(lambda z: aug_F(z, x0, tw), xx, G, Ja, 1e-3, 40)
                    xx, a = _backtrack(lambda z: aug_F(z, x0, tw), xx, step, G)
                    if precond == "fd" and (nk > refresh or a < 0.5):
                        Jc = self.fd_jacobian(xx[:-1], kp)
                        nfd += 1
                        if verbose > 1:
                            print(f"    (gmres {nk}, step {a:g}: Jacobian refreshed)", flush=True)
                    if not np.all(np.isfinite(xx)):
                        break
                if ok:
                    break
                h *= 0.5
                if verbose:
                    print(f"  step {k}: no convergence, ds -> {h:.3g}", flush=True)
            if not ok:
                break
            tn = xx - x
            tn /= np.sqrt(np.sum(w * tn * tn))
            if np.sign(tn[-1]) != np.sign(t[-1]) and k > 0:
                folds.append(len(out))
            t, x = tn, xx
            out.append((x[-1], x[:-1].copy()))
            if save is not None:
                save(out)
            if verbose:
                print(f"  cont {k}: eps {x[-1]:+.5f}  R {self.R(x[:-2], kp):.5f}  zmax {x[:-2].max():.4f}"
                      f"  zmin {x[:-2].min():.4f}  ds {h:.3g}  (fd Jacobians {nfd})", flush=True)
            if not (eps_range[0] <= x[-1] <= eps_range[1]):
                break
            if stop is not None and stop(x):
                break
        self.set_eps(eps0)
        return out, folds

    # ------------------------------------------------------------ energy
    def energy(self, y, kp, nquad=8):
        """Energy per area relative to the flat surface, U = int_0^1 <zeta, U'(s zeta)> ds
        (Gauss-Legendre in s), <f, g> = (1/A) int f g dx dy (consistent P2 mass for "fe")."""
        x, w = np.polynomial.legendre.leggauss(nquad)
        u = y[:-1]
        z = self.E @ u
        A = self.mesh.lat.area
        out = 0.0
        for si, wi in zip(0.5 * (x + 1), 0.5 * w):
            zeta, xi, f, ten = self.fields(si * u, kp, tangent=False)
            g = zeta.v + ten.v - f.v
            # FE tension: pair with the consistent mass (z^T Mc Mc^-1 r = z^T r, the weak form)
            out += wi * ((z @ (self.fe["Mc"] @ g)) if self.fe is not None else (self.wm @ (z * g))) / A
        return out

    def mass(self, y, kp):
        """m = <grad_x zeta, G^-1 grad_x zeta>: kinetic coefficient of a uniform
        translation (per area); needs the full (non-invariant) DN operator."""
        z = self.E @ y[:-1]
        surf = BEMSurface(self.mesh, kp * z, sym=False, **self.bem_kw)
        Gl, _ = surf.dn_matrices()
        G = kp * Gl
        zx = kp * (self.Dx @ z)
        N = self.N
        B = np.zeros((N + 1, N + 1))
        B[:N, :N] = G
        B[:N, N] = 1.0
        B[N, :N] = self.wm
        phi = np.linalg.solve(B, np.r_[zx, 0.0])[:N]
        return float(self.wm @ (zx * phi) / self.mesh.lat.area)


def stress_free_kp(model, u0, kp0=1.0, h=0.01, tol=1e-5, maxit=8, verbose=False):
    """kp* = argmin_kp E(kp) (energy per area of the relaxed hexagon), parabolic steps.
    Returns (kp*, y*, dict(E, dE, d2E at kp*))."""
    cache = {}
    y = np.r_[u0, 0.0]

    def E(kp, y0):
        k = round(kp, 10)
        if k not in cache:
            yy, ok, _ = model.solve(y0[:-1], kp, lam0=y0[-1])
            if not ok:
                raise RuntimeError(f"static solve failed at kp = {kp}")
            cache[k] = (model.energy(yy, kp), yy)
        return cache[k]

    kp = kp0
    for it in range(maxit):
        e0, y = E(kp, y)
        em, _ = E(kp - h, y)
        ep, _ = E(kp + h, y)
        d1 = (ep - em) / (2 * h)
        d2 = (ep - 2 * e0 + em) / h**2
        step = -d1 / d2
        if verbose:
            print(f"  kp {kp:.6f}  E {e0:.8e}  dE {d1:.3e}  d2E {d2:.4e}  step {step:.2e}", flush=True)
        step = float(np.clip(step, -2 * h, 2 * h))
        kp += step
        if abs(step) < tol:
            break
        h = min(h, max(2 * abs(step), 2e-3))
    e0, y = E(kp, y)
    em, _ = E(kp - h, y)
    ep, _ = E(kp + h, y)
    return kp, y, dict(E=e0, dE=(ep - em) / (2 * h), d2E=(ep - 2 * e0 + em) / h**2, h=h)


def long_wave_speeds(model_fn, mesh, u, kp, lam=0.0, de=0.005, dkp=0.005, verbose=False, r0=1.0,
                     method="hf", eta=0.002):
    """Acoustic speeds (c_T, c_L) of the hexagon lattice from its long-wave elasticity:

        m c_T^2 = E_sh'' / 4 - kp E' / 4,     m c_L^2 = (kp^2 E'' + E_sh'') / 4 - kp E' / 2,

    E(kp) the energy per area of the relaxed hexagon at lattice wavenumber kp, E_sh(e) that
    of the relaxed lattice under the pure shear F = diag(1 + e, 1 - e) (C2v), and m the
    kinetic coefficient of a uniform translation (BEMHex.mass). Derivation: W(F) = det F E
    expanded about the (pre-stressed) state; isotropic in strain by hexagonal symmetry.
    model_fn(mesh) -> BEMHex on that mesh (same mu, eps).

    method "hf" (default) takes the derivatives from the stresses dE/dkp and dE_sh/de at fixed
    nodal shape (Hellmann-Feynman; central differences of step eta in kp or e at the solved
    states), differenced once between the solved states; "energy" differences the energies of
    the solved states twice. The discrete energy (path integral of the collocation residual) is
    not exactly the potential of the residual, so "energy" carries a first-order error from the
    shape (it fails for tall, sharp spikes: mu = 10 upper branch); "hf" does not. Both are
    returned (keys *_energy); c_T, c_L use `method`."""
    from .mesh import deformed, interpolate
    base = model_fn(mesh)
    y0 = np.r_[u, lam]
    out = {}
    Ek = {}
    y0, ok, _ = base.solve(y0[:-1], kp, lam0=lam)
    if not ok:
        raise RuntimeError("static solve failed at the base kp")
    dydk = base.dy_dkp(y0, kp)
    Sk = {}
    for s in (-1, 0, 1):
        yp = y0 + s * dkp * dydk
        yy, ok, _ = base.solve(yp[:-1], kp + s * dkp, lam0=yp[-1])
        if not ok:
            raise RuntimeError(f"static solve failed at kp = {kp + s * dkp}")
        k = kp + s * dkp
        Ek[s] = base.energy(yy, k)
        if method == "hf":
            Sk[s] = (base.energy(yy, k + eta) - base.energy(yy, k - eta)) / (2 * eta)
        if s == 0:
            y0 = yy
    E0 = Ek[0]
    dE_en = (Ek[1] - Ek[-1]) / (2 * dkp)
    d2E_en = (Ek[1] - 2 * E0 + Ek[-1]) / dkp**2
    Es, Ss = {}, {}

    def volume(md, y):
        return np.ones(md.N) @ (md.fe["Mc"] @ (md.E @ y[:-1])) / md.mesh.lat.area

    def sheared(e):
        dm = deformed(mesh, np.diag([1 + e, 1 - e]))
        dm.group = "c2v"
        return model_fn(dm)

    # the sheared states are solved in the C2v-reduced discretisation; its undeformed energy
    # differs from the C6v one by a small discretisation offset (the quadrature is not exactly
    # C6v-symmetric), which 1/de^2 would amplify: take the reference from C2v as well
    for s in (-1, 0, 1):
        md = sheared(s * de)
        # predictor: the undeformed surface evaluated at x_ref = x + w(r) (F^-1 x - x),
        # w = 1 - exp(-(r/r0)^2): the peak keeps its (round) shape, the far field follows the
        # lattice (an affinely sheared tip is far from equilibrium for sharp peaks)
        uf = base.E @ y0[:-1]
        xd = md.mesh.xy
        w = 1.0 - np.exp(-np.sum(xd**2, 1) / r0**2)
        xr = xd + w[:, None] * (mesh.xy - xd)
        ud = np.linalg.lstsq(md.E, interpolate(mesh, uf, xr), rcond=None)[0]
        yy, ok, _ = md.solve(ud, kp, lam0=y0[-1])
        if not ok:
            raise RuntimeError("shear solve failed")
        Es[s] = md.energy(yy, kp)
        if method == "hf":
            mp, mm = sheared(s * de + eta), sheared(s * de - eta)
            Ss[s] = (mp.energy(yy, kp) - mm.energy(yy, kp)
                     + yy[-1] * (volume(mp, yy) - volume(mm, yy))) / (2 * eta)
        if verbose:
            print(f"  shear {s * de:+.3f}: E {Es[s]:.8e}" + (f" sigma {Ss[s]:+.6e}" if Ss else ""), flush=True)
    d2s_en = (Es[1] - 2 * Es[0] + Es[-1]) / de**2
    if method == "hf":
        dE, d2E, d2s = Sk[0], (Sk[1] - Sk[-1]) / (2 * dkp), (Ss[1] - Ss[-1]) / (2 * de)
    elif method == "energy":
        dE, d2E, d2s = dE_en, d2E_en, d2s_en
    else:
        raise ValueError(method)
    m = base.mass(y0, kp)
    cT2 = (d2s / 4 - kp * dE / 4) / m
    cL2 = ((kp**2 * d2E + d2s) / 4 - kp * dE / 2) / m
    out.update(E=E0, E_c2v=Es[0], dE=dE, d2E=d2E, d2E_shear=d2s, m=m, cT=np.sqrt(cT2), cL=np.sqrt(cL2),
               dE_energy=dE_en, d2E_energy=d2E_en, d2E_shear_energy=d2s_en, method=method, y=y0)
    return out
