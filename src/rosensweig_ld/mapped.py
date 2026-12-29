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

The derivative with respect to the surface is the exact derivative of this discrete
operator (truncation depth H held fixed): with A Phi = R(psi) and G psi = L Phi - ...,
dG[h] psi = -P (dA[h] Phi0) + (explicit terms), P = L A_q^{-1} formed once per (zeta, q)
by an adjoint solve. This keeps the Hessian the derivative of the discrete gradient, so
the Goldstone modes stay at zero to rounding. The continuum shape derivative (Lannes 2005),
dG[h] psi = -G(h w) - div(h V), differs from it by the truncation error (~1e-4 for the
tall cones of the upper branch, enough to spoil acoustic frequencies omega^2 ~ q^2);
it is kept as `apply_lannes` for checks.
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
    """bottom=None: deep region, cut at H = depth + max|zeta| with phi_z = |D| phi.
    bottom=r: a layer of fixed depth `depth` (bottom at z = -depth) on a half-space of
    permeability ratio r, phi_z = r |D| phi (r = 0: rigid bottom, Neumann)."""

    def __init__(self, ns=24, depth=1.5, cache=12, bottom=None):
        self.ns = ns
        self.depth = depth
        self.bottom = bottom
        self.s, self.D = cheb(ns - 1)
        self.D2 = self.D @ self.D
        self._cache = {}
        self._cache_size = cache

    # ------------------------------------------------------------ matrix
    def _fields(self, ctx, z):
        H = self.depth if self.bottom is not None else self.depth + np.abs(z).max()
        if H + z.min() <= 0:
            raise ValueError("surface touches the bottom")
        a = H + z
        zx, zy = ctx.grad(Dual(z + 0j))
        gx, gy = zx.v.real, zy.v.real
        bx, by = gx / a, gy / a
        dbx, _ = ctx.grad(Dual(bx + 0j))
        _, dby = ctx.grad(Dual(by + 0j))
        divb = (dbx.v + dby.v).real
        return a, gx, gy, bx, by, divb

    def data(self, ctx, z):
        """dict(G, Phi, P) for surface z at ctx.q (cached).

        G: K x K DN matrix on Bloch functions; Phi: (K, ns, K) interior solutions for the
        basis Dirichlet data; P: K x (K ns) = L A^{-1} (output functional through the solve).
        """
        key = (z.tobytes(), tuple(np.round(ctx.q, 15)), id(ctx.cell), self.bottom, self.depth)
        if key in self._cache:
            return self._cache[key]
        cell = ctx.cell
        K, ns = cell.K, self.ns
        s, D, D2 = self.s, self.D, self.D2
        a, gx, gy, bx, by, divb = self._fields(ctx, z)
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
        rb = 1.0 if self.bottom is None else float(self.bottom)
        top = np.arange(K) * ns
        bot = top + ns - 1
        A[top] = 0.0
        A[top, top] = 1.0
        A[bot] = np.kron(C(2.0 / a), D[-1][None, :]) - np.kron(np.diag(rb * np.sqrt(kk) + 0j), Is[-1][None, :])
        R = np.zeros((K * ns, K), complex)
        R[top, np.arange(K)] = 1.0
        Cf = C(2.0 * (1.0 + gx**2 + gy**2) / a)
        Lm = np.kron(Cf, D[0][None, :])                        # K x K ns
        X = np.linalg.solve(A.T, Lm.T)                         # A^T X = L^T
        P = X.T
        Phi = np.linalg.solve(A, R).reshape(K, ns, K)
        G = Lm @ Phi.reshape(K * ns, K) \
            - (C(gx) * (1j * k[:, 0])[None, :] + C(gy) * (1j * k[:, 1])[None, :])
        ent = dict(G=G, Phi=Phi, P=P)
        if len(self._cache) >= self._cache_size:
            self._cache.pop(next(iter(self._cache)))
        self._cache[key] = ent
        return ent

    def matrix(self, ctx, z):
        """G(z) on Bloch functions at ctx.q, K x K (z: real periodic grid function)."""
        return self.data(ctx, z)["G"]

    # ------------------------------------------------------------- apply
    def apply(self, ctx, zeta, psi):
        """G(zeta) psi for Duals (value periodic, tangent Bloch at ctx.q)."""
        z = np.ascontiguousarray(zeta.v.real)
        ctx0 = ctx if not np.any(ctx.q) else _ctx0(ctx)
        e0 = self.data(ctx0, z)
        p0 = ctx0.to_basis(psi.v)
        val = ctx0.to_grid(e0["G"] @ p0)
        need_t = not (_isz(psi.t) and _isz(zeta.t))
        if not need_t:
            return Dual(val, 0)
        eq = self.data(ctx, z)
        t = 0
        if not _isz(psi.t):
            t = ctx.to_grid(ctx.to_basis(psi.t) @ eq["G"].T)
        if not _isz(zeta.t):
            t = t + self._shape_tangent(ctx, ctx0, z, e0, eq, p0, psi.v, zeta.t)
        return Dual(val, t)

    def _shape_tangent(self, ctx, ctx0, z, e0, eq, p0, psi0, h):
        K, ns = ctx.cell.K, self.ns
        D, D2 = self.D, self.D2
        sp1 = (self.s + 1.0)[:, None, None]
        a, gx, gy, bx, by, divb = self._fields(ctx0, z)
        # interior solution for psi0 on the grid, s-levels first
        Ph = ctx0.to_grid(np.einsum("kjm,m->jk", e0["Phi"], p0))      # ns x M x M
        DP = np.einsum("ij,jxy->ixy", D, Ph)
        D2P = np.einsum("ij,jxy->ixy", D2, Ph)
        DPx, DPy = ctx0.grad(Dual(DP))
        DPx, DPy = DPx.v, DPy.v
        px, py = ctx0.grad(Dual(psi0))
        # field perturbations (Bloch tangents at ctx.q)
        hx, hy = ctx.grad(Dual(0 * z, h))
        dgx, dgy = hx.t, hy.t
        dbx = dgx / a - gx * h / a**2
        dby = dgy / a - gy * h / a**2
        ddivb = ctx.div(Dual(0 * z, dbx), Dual(0 * z, dby)).t
        db2 = 2.0 * (bx * dbx + by * dby)
        d4a = -8.0 * h / a**3
        d2a = -2.0 * h / a**2
        dfo = 4.0 * (gx * dgx + gy * dgy) / a - 2.0 * (1.0 + gx**2 + gy**2) * h / a**2
        e = (Ellipsis, None, slice(None), slice(None))   # insert the s axis before x, y
        r = sp1 * (-2.0 * (dbx[e] * DPx + dby[e] * DPy) + (db2 - ddivb)[e] * DP) \
            + sp1**2 * db2[e] * D2P + d4a[e] * D2P
        r[..., 0, :, :] = 0.0
        r[..., -1, :, :] = d2a * DP[-1]
        rb = ctx.to_basis(r)                                   # (..., ns, K)
        rv = np.swapaxes(rb, -1, -2).reshape(rb.shape[:-2] + (K * ns,))
        out = -rv @ eq["P"].T                                  # (..., K)
        out = out + ctx.to_basis(dfo * DP[0] - (dgx * px.v + dgy * py.v))
        return ctx.to_grid(out)

    def apply_lannes(self, ctx, zeta, psi):
        """Same as apply, with the continuum shape derivative for the zeta tangent."""
        z = np.ascontiguousarray(zeta.v.real)
        ctx0 = ctx if not np.any(ctx.q) else _ctx0(ctx)
        gv = ctx.to_grid(self.matrix(ctx0, z) @ ctx.to_basis(psi.v))
        Gq = self.matrix(ctx, z)
        t = 0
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
        return Dual(gv, t)


def _ctx0(ctx):
    from .dn import Ctx
    if not hasattr(ctx, "_ctx0"):
        ctx._ctx0 = Ctx(ctx.cell)
    return ctx._ctx0
