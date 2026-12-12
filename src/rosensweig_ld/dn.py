"""Full hydro-magnetic model on the spectral cell (plan stage 4): deep layer, linear mu_r.

Energy gradient (units rho = g = sigma = 1, mu_0 = 1):

    dU/dzeta = rho g zeta - sigma div( grad zeta / sqrt(1 + |grad zeta|^2) ) - f[zeta] + const,

with f the normal magnetic traction f = (mu - 1)/2 (mu H_n^2 + H_t^2) evaluated on the
fluid side. The magnetostatic problem is written with Dirichlet-Neumann operators of
the two regions (derivation notes, finite-mu section): with xi_i, xi_o the surface
traces of the perturbation potentials (H = H_0 z_hat - grad phi),

    xi_i - xi_o = (H_i - H_o) zeta,      mu G(zeta) xi_i = -G(-zeta) xi_o,
    =>  [mu G(zeta) + G(-zeta)] xi_i = (H_i - H_o) G(-zeta) zeta,

where G(zeta) is the DN operator of the region below z = zeta (outward normal (-grad zeta, 1))
and G(-zeta) that of the region above, reflected. H_i is chosen so that the flat-surface
coefficient A_m = mu (mu - 1)^2 H_i^2 / (mu + 1) equals 2 (1 + eps).

DN operator, two backends (`dn=`):
  "series"  Craig-Sulem field expansion (Taylor expansion of exp(|k| zeta)) to a given order,
            evaluated pseudospectrally; converges for k_c R <~ 0.08 (k_c zeta_max <~ 0.55).
  "mapped"  non-perturbative mapped Fourier-Chebyshev Laplace solve (mapped.py), with the
            surface derivative from the shape-derivative formula; spectrally convergent
            for any smooth surface (tested to k_c zeta_max = 1.3).

Linearisation: every quantity is carried as a `Dual` = (value, tangent), where the value
is periodic and the tangent is the periodic part of a Bloch function at q. Products use
the value pointwise, Fourier multipliers use the symbol at G for the value and at q + G
for the tangent. The tangent of the energy gradient in direction dzeta is U''[zeta0] dzeta,
exactly (to series and truncation order); the magnetostatic solve is differentiated as
xi' = -A(q)^-1 [d/dzeta of the residual].
"""

import numpy as np

from .base import Model
from .model import RHO, G as GRAV, SIGMA, L as L_flat


# ------------------------------------------------------------------- duals
class Dual:
    """Value (M x M) and tangent (B x M x M, or the scalar 0)."""
    __slots__ = ("v", "t")

    def __init__(self, v, t=0):
        self.v = v
        self.t = t

    @staticmethod
    def _parts(o):
        return (o.v, o.t) if isinstance(o, Dual) else (o, 0)

    def __add__(self, o):
        v, t = self._parts(o)
        return Dual(self.v + v, self.t + t)

    __radd__ = __add__

    def __sub__(self, o):
        v, t = self._parts(o)
        return Dual(self.v - v, self.t - t)

    def __rsub__(self, o):
        v, t = self._parts(o)
        return Dual(v - self.v, t - self.t)

    def __neg__(self):
        return Dual(-self.v, -self.t)

    def __mul__(self, o):
        v, t = self._parts(o)
        return Dual(self.v * v, self.t * v + self.v * t)

    __rmul__ = __mul__

    def __truediv__(self, o):
        v, t = self._parts(o)
        return Dual(self.v / v, (self.t * v - self.v * t) / v**2)

    def sqrt(self):
        s = np.sqrt(self.v)
        return Dual(s, self.t / (2 * s))


def _isz(t):
    return np.isscalar(t) and t == 0


class Ctx:
    """Grid symbols of a cell for value (q = 0) and tangent (Bloch q) parts."""

    def __init__(self, cell, q=(0.0, 0.0)):
        self.cell = cell
        M = cell.M
        mi = np.rint(np.fft.fftfreq(M) * M).astype(int)
        Mi, Ni = np.meshgrid(mi, mi, indexing="ij")
        K0 = Mi[..., None] * cell.b[0] + Ni[..., None] * cell.b[1]
        if M % 2 == 0:  # Nyquist row/column: no derivative symbol
            nyq = (np.abs(Mi) == M // 2) | (np.abs(Ni) == M // 2)
        else:
            nyq = np.zeros((M, M), bool)
        self.q = np.asarray(q, float)
        self.K0 = np.where(nyq[..., None], 0.0, K0)
        self.Kq = np.where(nyq[..., None], 0.0, K0 + self.q)
        self.a0 = np.linalg.norm(self.K0, axis=-1)
        self.aq = np.linalg.norm(self.Kq, axis=-1)
        self.bi = cell.idx[:, 0] % M
        self.bj = cell.idx[:, 1] % M
        self.M = M

    # basis <-> grid (last two axes)
    def to_grid(self, C):
        C = np.asarray(C)
        A = np.zeros(C.shape[:-1] + (self.M, self.M), complex)
        A[..., self.bi, self.bj] = C
        return np.fft.ifft2(A) * self.M**2

    def to_basis(self, f):
        return (np.fft.fft2(f) / self.M**2)[..., self.bi, self.bj]

    def _mult(self, d, s0, sq):
        v = np.fft.ifft2(s0 * np.fft.fft2(d.v))
        t = 0 if _isz(d.t) else np.fft.ifft2(sq * np.fft.fft2(d.t))
        return Dual(v, t)

    def absd(self, d):
        return self._mult(d, self.a0, self.aq)

    def grad(self, d):
        return (self._mult(d, 1j * self.K0[..., 0], 1j * self.Kq[..., 0]),
                self._mult(d, 1j * self.K0[..., 1], 1j * self.Kq[..., 1]))

    def div(self, dx, dy):
        return (self._mult(dx, 1j * self.K0[..., 0], 1j * self.Kq[..., 0])
                + self._mult(dy, 1j * self.K0[..., 1], 1j * self.Kq[..., 1]))


def dn_apply(ctx, zeta, psi, order=8):
    """G(zeta) psi for the deep region below z = zeta (Craig-Sulem field expansion).

    psi(x) = sum_n zeta^n/n! |D|^n A, G psi = sum_n zeta^n/n! |D|^{n+1} A
             - sum_n grad(zeta^{n+1}/(n+1)!) . grad(|D|^n A), solved order by order for A.
    """
    zn = [Dual(np.ones_like(zeta.v)), zeta]
    for n in range(2, order + 2):
        zn.append(zn[-1] * zeta * (1.0 / n))
    gzn = [None] + [ctx.grad(z) for z in zn[1:]]
    A = [psi]
    FA = {}   # Fourier transform of A_k (value, tangent)
    P = {}
    gP = {}

    def F(k):
        if k not in FA:
            d = A[k]
            FA[k] = (np.fft.fft2(d.v), 0 if _isz(d.t) else np.fft.fft2(d.t))
        return FA[k]

    def _inv(Fk, s0, sq):
        v = np.fft.ifft2(s0 * Fk[0])
        t = 0 if _isz(Fk[1]) else np.fft.ifft2(sq * Fk[1])
        return Dual(v, t)

    def Pw(n, k):  # |D|^n A_k
        if n == 0:
            return A[k]
        if (n, k) not in P:
            P[(n, k)] = _inv(F(k), ctx.a0**n, ctx.aq**n)
        return P[(n, k)]

    def gradP(n, k):
        if (n, k) not in gP:
            Fk = F(k)
            gP[(n, k)] = tuple(_inv(Fk, 1j * ctx.K0[..., i] * ctx.a0**n,
                                    1j * ctx.Kq[..., i] * ctx.aq**n) for i in (0, 1))
        return gP[(n, k)]

    for j in range(1, order + 1):
        acc = zn[1] * Pw(1, j - 1)
        for n in range(2, j + 1):
            acc = acc + zn[n] * Pw(n, j - n)
        A.append(-acc)
    out = Pw(1, 0)
    for j in range(1, order + 1):
        for n in range(0, j + 1):
            out = out + (Pw(n + 1, j) if n == 0 else zn[n] * Pw(n + 1, j - n))
        for n in range(0, j):
            gx, gy = gradP(n, j - 1 - n)
            zx, zy = gzn[n + 1]
            out = out - (zx * gx + zy * gy)
    return out


# ------------------------------------------------------------ the model
class DNModel(Model):
    def __init__(self, eps=0.0, mu=2.0, order=8, dn="series", ns=24, backend=None):
        self.eps = float(eps)
        self.mu = float(mu)
        self.order = int(order)
        self.dn = dn
        self.ns = ns
        if dn == "mapped":
            from .mapped import MappedDN
            self.backend = backend if backend is not None else MappedDN(ns=ns)
            self.bloch_form = "direct"  # see bloch.py: keeps the Goldstone modes exact
        else:
            self.backend = None
        self.A_m = 2.0 * np.sqrt(RHO * GRAV * SIGMA) * (1.0 + self.eps)
        self.H_i = np.sqrt(self.A_m * (self.mu + 1) / (self.mu * (self.mu - 1) ** 2))
        self.beta = (self.mu - 1) / (self.mu + 1)
        self._cache = {}

    def _base(self, cell, c, Hi=None):
        """Cached q = 0 data of a state: (ctx0, zeta0 grid, A0, xi0 grid)."""
        Hi = self.H_i if Hi is None else Hi
        key = (id(cell), np.asarray(c).tobytes(), Hi)
        if key not in self._cache:
            if len(self._cache) > 8:
                self._cache.clear()
            ctx0 = Ctx(cell)
            z0 = ctx0.to_grid(c).real
            A0 = self._A(ctx0, z0)
            D = Hi * (1.0 - self.mu)
            rhs = D * ctx0.to_basis(self.G_apply(ctx0, Dual(-z0), Dual(z0 + 0j)).v)
            xi0 = ctx0.to_grid(self._solve(A0, rhs, ctx0))
            self._cache[key] = (ctx0, z0, A0, xi0)
        return self._cache[key]

    def with_eps(self, eps):
        return DNModel(eps, self.mu, self.order, self.dn, self.ns, self.backend)

    def G_apply(self, ctx, zeta, psi):
        if self.backend is not None:
            return self.backend.apply(ctx, zeta, psi)
        return dn_apply(ctx, zeta, psi, self.order)

    def L(self, k):
        return L_flat(k, self.eps)

    def G0(self, k):
        return np.abs(k)

    # ---------------------------------------------------- building blocks
    def _dn_matrix(self, ctx, z0, sign=1.0):
        """G(sign * zeta0) on Bloch functions at ctx.q, as a K x K matrix."""
        if self.backend is not None:
            return self.backend.matrix(ctx, np.ascontiguousarray(sign * z0))
        E = ctx.to_grid(np.eye(ctx.cell.K))
        out = dn_apply(ctx, Dual(sign * z0), Dual(np.zeros_like(z0), E), self.order)
        return ctx.to_basis(out.t).T

    def _A(self, ctx, z0):
        return self.mu * self._dn_matrix(ctx, z0, 1.0) + self._dn_matrix(ctx, z0, -1.0)

    def _solve(self, A, rhs, ctx):
        """Solve A x = rhs on the basis; at q = 0 the constant mode is dropped."""
        keep = np.linalg.norm(ctx.cell.G + ctx.q, axis=1) > 1e-12
        x = np.zeros(rhs.shape, complex)
        x[keep] = np.linalg.solve(A[np.ix_(keep, keep)], rhs[keep])
        return x

    def _magnetic_residual(self, ctx, zeta, xi, Hi):
        D = Hi * (1.0 - self.mu)  # H_i - H_o
        return (self.mu * self.G_apply(ctx, zeta, xi)
                + self.G_apply(ctx, -zeta, xi - D * zeta))

    def traction(self, ctx, zeta, xi, Hi):
        """f = (mu - 1)/2 (mu H_n^2 + H_t^2) on the fluid side, as a Dual."""
        gxi = self.G_apply(ctx, zeta, xi)
        zx, zy = ctx.grad(zeta)
        xx, xy = ctx.grad(xi)
        s2 = 1.0 + zx * zx + zy * zy
        pz = (gxi + zx * xx + zy * xy) / s2
        px, py = xx - pz * zx, xy - pz * zy
        Hz = Hi - pz
        HN = (zx * px + zy * py) + Hz          # H . (-grad zeta, 1) with H = (-px, -py, Hz)
        H2 = px * px + py * py + Hz * Hz
        Hn2 = HN * HN / s2
        return 0.5 * (self.mu - 1.0) * (self.mu * Hn2 + (H2 - Hn2))

    def _grad_dual(self, ctx, zeta, xi, Hi, Am_scale=1.0):
        zx, zy = ctx.grad(zeta)
        s = (1.0 + zx * zx + zy * zy).sqrt()
        tension = -SIGMA * ctx.div(zx / s, zy / s)
        f = self.traction(ctx, zeta, xi, Hi)
        return RHO * GRAV * zeta + tension - f, f

    # ------------------------------------------------------ Model interface
    def gradient(self, cell, c):
        ctx, z0, _, xi = self._base(cell, c)
        g, _ = self._grad_dual(ctx, Dual(z0), Dual(xi), self.H_i)
        out = ctx.to_basis(g.v)
        out[cell.i0] = 0.0
        return out

    def dgrad_deps(self, cell, c):
        # f is proportional to H_i^2, i.e. to A_m = 2 (1 + eps)
        ctx, z0, _, xi = self._base(cell, c)
        f = self.traction(ctx, Dual(z0), Dual(xi), self.H_i)
        out = -ctx.to_basis(f.v) / (1.0 + self.eps)
        out[cell.i0] = 0.0
        return out

    def hessian_apply(self, cell, c, q, V):
        _, z0, A0, xi0 = self._base(cell, c)
        ctx = Ctx(cell, q)
        dz = ctx.to_grid(np.asarray(V).T)                  # B x M x M
        zeta = Dual(z0, dz)
        R = self._magnetic_residual(ctx, zeta, Dual(xi0), self.H_i)
        Aq = A0 if not np.any(ctx.q) else self._A(ctx, z0)
        dxi = -self._solve(Aq, ctx.to_basis(R.t).T, ctx)    # K x B
        xi = Dual(xi0, ctx.to_grid(dxi.T))
        g, _ = self._grad_dual(ctx, zeta, xi, self.H_i)
        return ctx.to_basis(g.t).T

    def mobility(self, cell, c, q):
        ctx = Ctx(cell, q)
        z0 = ctx.to_grid(c).real
        return self._dn_matrix(ctx, z0, 1.0)

    # ---------------------------------------------------------- utilities
    def traction_grid(self, cell, c, Hi=None):
        """Magnetic traction f(x) on the cell grid (value only)."""
        Hi = self.H_i if Hi is None else Hi
        ctx, z0, _, xi = self._base(cell, c, Hi)
        return self.traction(ctx, Dual(z0), Dual(xi), Hi).v.real

    def hex_lower_branch_guess(self):
        """Amplitude-equation estimate R = -2 eps / gamma on the unstable branch near onset,
        gamma = (3/2) beta A_m kc^2 (derivation notes, Gamma-point section). Use eps < 0."""
        return -2.0 * self.eps / (1.5 * self.beta * self.A_m)

    def omega2_B_prediction(self, R):
        """(I-6): omega_B^2 = 3 gamma kc R / rho = 9 beta (1 + eps) g kc^2 R."""
        return 9.0 * self.beta * (1.0 + self.eps) * GRAV * R
