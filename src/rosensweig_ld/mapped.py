"""Non-perturbative DN operator: mapped Fourier-Chebyshev solve of Laplace's equation.

The deep region below z = zeta(x) is cut at z = -H, where the exact condition for a
harmonic function decaying downward, phi_z = |D| phi, closes the problem (H > max|zeta|;
exact for every Bloch q, including q -> 0). The map z = -H + a(x)(s + 1)/2, a = H + zeta,
takes the strip to s in [-1, 1]. With b = grad a / a,

    Delta_x Phi - 2 (s+1) b . grad Phi_s + (s+1) (|b|^2 - div b) Phi_s
        + [ (s+1)^2 |b|^2 + 4/a^2 ] Phi_ss = 0,
    Phi(s = 1) = psi,      (2/a) Phi_s - |D| Phi = 0 at s = -1,
    G psi = (2/a)(1 + |grad zeta|^2) Phi_s(s = 1) - grad zeta . grad psi.

Every coefficient is (periodic function of x) x (polynomial in s), so the collocation
matrix is a sum of Kronecker products: Fourier-Galerkin on the cell basis (Bloch symbols
at q + G) times Chebyshev collocation in s. It is formed densely and solved for all basis
right-hand sides, which gives G(zeta) on Bloch functions as a K x K matrix.

The derivative with respect to the surface uses the shape-derivative formula
(Lannes 2005): dG(zeta)[h] psi = -G(zeta)(h w) - div(h V),
w = (G psi + grad zeta . grad psi) / (1 + |grad zeta|^2), V = grad psi - w grad zeta,
so only G(zeta0) itself is needed (at q for the tangent part).
"""

import numpy as np

from .dn import Dual, _isz


def cheb(N):
    """Chebyshev-Gauss-Lobatto points s_j = cos(pi j / N) (1 -> -1) and D (Trefethen)."""
    x = np.cos(np.pi * np.arange(N + 1) / N)
    c = np.ones(N + 1)
    c[0] = c[-1] = 2.0
    c *= (-1.0) ** np.arange(N + 1)
    X = np.tile(x, (N + 1, 1)).T
    dX = X - X.T
    D = np.outer(c, 1 / c) / (dX + np.eye(N + 1))
    D -= np.diag(D.sum(axis=1))
    return x, D


class MappedDN:
    def __init__(self, ns=24, depth=1.5, cache=12):
        self.ns = ns
        self.depth = depth
        self.s, self.D = cheb(ns - 1)
        self.D2 = self.D @ self.D
        self._cache = {}
        self._cache_size = cache

    # ------------------------------------------------------------ matrix
    def matrix(self, ctx, z):
        """G(z) on Bloch functions at ctx.q, K x K (z: real periodic grid function)."""
        key = (z.tobytes(), tuple(np.round(ctx.q, 15)), id(ctx.cell))
        if key in self._cache:
            return self._cache[key]
        cell = ctx.cell
        K, ns = cell.K, self.ns
        s, D, D2 = self.s, self.D, self.D2
        H = self.depth + np.abs(z).max()
        a = H + z
        zx, zy = ctx.grad(Dual(z + 0j))
        gx, gy = zx.v.real, zy.v.real
        bx, by = gx / a, gy / a
        dbx, _ = ctx.grad(Dual(bx + 0j))
        _, dby = ctx.grad(Dual(by + 0j))
        divb = (dbx.v + dby.v).real
        C = cell.conv_matrix
        k = cell.G + ctx.q
        kk = np.sum(k**2, axis=1)
        sp1 = s + 1.0
        Is = np.eye(ns)
        A = np.kron(np.diag(-kk + 0j), Is)
        A += np.kron(-2.0 * (C(bx) * (1j * k[:, 0])[None, :] + C(by) * (1j * k[:, 1])[None, :]),
                     sp1[:, None] * D)
        A += np.kron(C(bx**2 + by**2 - divb), sp1[:, None] * D)
        A += np.kron(C(bx**2 + by**2), (sp1**2)[:, None] * D2)
        A += np.kron(C(4.0 / a**2), D2)
        top = np.arange(K) * ns
        bot = top + ns - 1
        A[top] = 0.0
        A[top, top] = 1.0
        A[bot] = np.kron(C(2.0 / a), D[-1][None, :]) - np.kron(np.diag(np.sqrt(kk) + 0j), Is[-1][None, :])
        R = np.zeros((K * ns, K), complex)
        R[top, np.arange(K)] = 1.0
        Phi = np.linalg.solve(A, R).reshape(K, ns, K)
        Phis_top = np.einsum("j,kjm->km", D[0], Phi)
        G = C(2.0 * (1.0 + gx**2 + gy**2) / a) @ Phis_top \
            - (C(gx) * (1j * k[:, 0])[None, :] + C(gy) * (1j * k[:, 1])[None, :])
        if len(self._cache) >= self._cache_size:
            self._cache.pop(next(iter(self._cache)))
        self._cache[key] = G
        return G

    # ------------------------------------------------------------- apply
    def apply(self, ctx, zeta, psi):
        """G(zeta) psi for Duals (value periodic, tangent Bloch at ctx.q)."""
        z = np.ascontiguousarray(zeta.v.real)
        ctx0 = ctx if not np.any(ctx.q) else _ctx0(ctx)
        G0 = self.matrix(ctx0, z)
        gv = ctx.to_grid(G0 @ ctx.to_basis(psi.v))
        val = gv
        t = 0
        need_t = not (_isz(psi.t) and _isz(zeta.t))
        if not need_t:
            return Dual(val, 0)
        Gq = self.matrix(ctx, z)
        if not _isz(psi.t):
            t = ctx.to_grid(ctx.to_basis(psi.t) @ Gq.T)
        if not _isz(zeta.t):
            zx, zy = ctx.grad(Dual(z + 0j))
            px, py = ctx.grad(Dual(psi.v))
            w = (gv + zx.v * px.v + zy.v * py.v) / (1.0 + zx.v**2 + zy.v**2)
            Vx, Vy = px.v - w * zx.v, py.v - w * zy.v
            h = zeta.t
            hw = ctx.to_grid(ctx.to_basis(h * w) @ Gq.T)
            dv = ctx.div(Dual(0 * z, h * Vx), Dual(0 * z, h * Vy)).t
            t = t - hw - dv
        return Dual(val, t)


def _ctx0(ctx):
    from .dn import Ctx
    if not hasattr(ctx, "_ctx0"):
        ctx._ctx0 = Ctx(ctx.cell)
    return ctx._ctx0
