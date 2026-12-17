"""Doubly periodic Green's function of Laplace's equation on the hexagonal lattice.

    Delta G = -delta,   G_p(r) = sum_n exp(i q.R_n) / (4 pi |r - R_n|)   (R_n lattice vectors)

For q = 0 the lattice sum is defined by its spectral form
    G_p = -|z| / (2A) + (1/A) sum_{k != 0} exp(i k.rho) exp(-|k||z|) / (2|k|)
(A the cell area, k the reciprocal lattice), which fixes the additive constant; for
q != 0, k -> k + q and the k = 0 term is kept (no zero mode).

Evaluation (Ewald, splitting parameter xi):
    G_p = sum_n e^{iq.R_n} erfc(xi r_n) / (4 pi r_n)
        + 1/(4A) sum_k e^{i(k+q).rho} / |k+q| [E(|k+q|, z) + E(|k+q|, -z)]
        - [q = 0] 1/(2A) [z erf(xi z) + exp(-xi^2 z^2) / (xi sqrt(pi))],
    E(k, z) = exp(k z) erfc(k / (2 xi) + xi z).

BEM use: G_p = G0(d) + G_reg(d) with G0 = 1/(4 pi |d|) the free-space part of the central
image and G_reg smooth (harmonic) on the Wigner-Seitz cell. G_reg and its gradient are
tabulated on a box covering the WS cell (plus a margin) and interpolated with tensor
cubic Lagrange polynomials (`Table`).
"""

import numpy as np
from scipy.special import erfc, erfcx, erf
import numba as nb

SQ3 = np.sqrt(3.0)


class Lattice:
    """Hexagonal lattice with reciprocal basis b1 = kp (1, 0), b2 = kp (-1/2, sqrt3/2),
    optionally deformed by the affine map x -> F x (direct vectors a_i -> F a_i)."""

    def __init__(self, kp=1.0, F=None):
        self.kp = float(kp)
        b0 = self.kp * np.array([[1.0, 0.0], [-0.5, SQ3 / 2]])
        a0 = 2 * np.pi * np.linalg.inv(b0).T                   # rows a1, a2
        self.F = np.eye(2) if F is None else np.asarray(F, float)
        self.a = a0 @ self.F.T
        self.b = 2 * np.pi * np.linalg.inv(self.a).T
        self.area = abs(np.linalg.det(self.a))
        self.alen = np.linalg.norm(a0[0])
        self.R_ws = self.alen / SQ3                            # WS hexagon vertex radius (undeformed)
        ang = np.deg2rad(60 * np.arange(6))
        V = self.R_ws * np.stack([np.cos(ang), np.sin(ang)], -1) @ self.F.T
        self.ext = np.abs(V).max(0)                            # half extents of the (deformed) cell
        self.ext0 = np.abs(V @ np.linalg.inv(self.F).T).max(0)  # ... of the undeformed cell
        self.key = (round(self.kp, 12),) + tuple(np.round(self.F.ravel(), 12))

    def points(self, rmax, basis=None):
        B = self.a if basis is None else basis
        hmin = abs(np.linalg.det(B)) / max(np.linalg.norm(B[0]), np.linalg.norm(B[1]))
        n = int(np.ceil(rmax / hmin)) + 2
        m = np.arange(-n, n + 1)
        M, N = np.meshgrid(m, m, indexing="ij")
        P = M.ravel()[:, None] * B[0] + N.ravel()[:, None] * B[1]
        return P[np.linalg.norm(P, axis=1) <= rmax]

    def reduce(self, xy):
        """Minimal-image representative of horizontal positions (..., 2) and the shifts."""
        xy = np.asarray(xy, float)
        f = xy @ np.linalg.inv(self.a)
        base = np.rint(f)
        best = None
        for dm in (-1, 0, 1):
            for dn in (-1, 0, 1):
                s = (base + np.array([dm, dn])) @ self.a
                d = xy - s
                r = np.sum(d**2, axis=-1)
                if best is None:
                    best, bs, bd = r, s, d
                else:
                    sel = r < best
                    best = np.where(sel, r, best)
                    bs = np.where(sel[..., None], s, bs)
                    bd = np.where(sel[..., None], d, bd)
        return bd, bs


def _E(k, z, xi):
    """exp(k z) erfc(k/(2 xi) + xi z), overflow-safe (k > 0)."""
    a = k / (2 * xi) + xi * z
    out = np.empty(np.broadcast(k, z).shape)
    pos = a >= 0
    kk = np.broadcast_to(k, out.shape)
    zz = np.broadcast_to(z, out.shape)
    aa = np.broadcast_to(a, out.shape)
    out[pos] = erfcx(aa[pos]) * np.exp(-kk[pos] ** 2 / (4 * xi**2) - xi**2 * zz[pos] ** 2)
    out[~pos] = np.exp(kk[~pos] * zz[~pos]) * erfc(aa[~pos])
    return out


def ewald(lat, d, q=None, xi=None, tol=1e-15, grad=True, chunk=20000):
    """G_p and grad G_p at displacements d (M x 3). Returns (G, gradG) (complex if q given)."""
    d = np.atleast_2d(np.asarray(d, float))
    xi = 0.6 * lat.kp if xi is None else xi
    qv = np.zeros(2) if q is None else np.asarray(q, float)
    bloch = q is not None and np.any(qv)
    rc = 6.2 / xi
    dmax = np.linalg.norm(d[:, :2], axis=1).max() if len(d) else 0.0
    R = lat.points(dmax + rc)
    kc = 2 * xi * np.sqrt(-np.log(tol) + 2)
    K = lat.points(kc + np.linalg.norm(qv), basis=lat.b) + qv
    kn = np.linalg.norm(K, axis=1)
    keep = kn > 1e-14
    K, kn = K[keep], kn[keep]
    ph = np.exp(1j * (R @ qv)) if bloch else np.ones(len(R))
    dt = complex if bloch else float
    G = np.zeros(len(d), dt)
    g = np.zeros((len(d), 3), dt)
    for s in range(0, len(d), chunk):
        D = d[s:s + chunk]
        # real space
        X = D[:, None, :2] - R[None]                       # m x n x 2
        z = D[:, None, 2]
        r = np.sqrt(np.sum(X**2, axis=-1) + z**2)
        r = np.where(r < 1e-300, np.inf, r)                # the singular central image is dropped only if d = 0
        er = erfc(xi * r)
        Gr = er / (4 * np.pi * r)
        G[s:s + chunk] += (Gr * ph).sum(1)
        if grad:
            dG = -(er / r**2 + 2 * xi / np.sqrt(np.pi) * np.exp(-(xi * r) ** 2) / r) / (4 * np.pi)
            w = (dG / r) * ph
            g[s:s + chunk, 0] += (w * X[..., 0]).sum(1)
            g[s:s + chunk, 1] += (w * X[..., 1]).sum(1)
            g[s:s + chunk, 2] += (w * z).sum(1)
        # reciprocal space
        zz = D[:, 2][:, None]
        Ep, Em = _E(kn[None], zz, xi), _E(kn[None], -zz, xi)
        e = np.exp(1j * (D[:, :2] @ K.T)) / (4 * lat.area * kn[None])
        term = e * (Ep + Em)
        if bloch:
            G[s:s + chunk] += term.sum(1)
        else:
            G[s:s + chunk] += term.real.sum(1)
        if grad:
            tz = e * kn[None] * (Ep - Em)
            if bloch:
                g[s:s + chunk, 0] += (1j * K[None, :, 0] * term).sum(1)
                g[s:s + chunk, 1] += (1j * K[None, :, 1] * term).sum(1)
                g[s:s + chunk, 2] += tz.sum(1)
            else:
                g[s:s + chunk, 0] += (1j * K[None, :, 0] * term).real.sum(1)
                g[s:s + chunk, 1] += (1j * K[None, :, 1] * term).real.sum(1)
                g[s:s + chunk, 2] += tz.real.sum(1)
        if not bloch:  # zero mode
            z1 = D[:, 2]
            G[s:s + chunk] -= (z1 * erf(xi * z1) + np.exp(-(xi * z1) ** 2) / (xi * np.sqrt(np.pi))) / (2 * lat.area)
            if grad:
                g[s:s + chunk, 2] -= erf(xi * z1) / (2 * lat.area)
    return G, g


def spectral(lat, d, q=None, kmax=60.0):
    """Plain spectral sum (converges for |z| bounded away from 0); for tests."""
    d = np.atleast_2d(np.asarray(d, float))
    qv = np.zeros(2) if q is None else np.asarray(q, float)
    K = lat.points(kmax, basis=lat.b) + qv
    kn = np.linalg.norm(K, axis=1)
    keep = kn > 1e-14
    K, kn = K[keep], kn[keep]
    z = np.abs(d[:, 2])[:, None]
    t = np.exp(1j * (d[:, :2] @ K.T) - kn[None] * z) / (2 * lat.area * kn[None])
    G = t.sum(1)
    if q is None or not np.any(qv):
        G = G.real - np.abs(d[:, 2]) / (2 * lat.area)
    return G


class Table:
    """G_reg = G_p - 1/(4 pi |d|) and its gradient on a box, cubic Lagrange interpolation.

    The grid is uniform in reference coordinates X = F^-1 x (horizontal), so that it deforms
    with the lattice: the interpolation error then varies smoothly with the deformation F
    (a grid fixed in x would shift relative to the sources as F changes, which spoils
    finite differences in F). The box covers the undeformed WS hexagon plus `margin` and z in zr.
    data: (4, nx, ny, nz) = (G_reg, d/dx, d/dy, d/dz) in physical coordinates (complex for Bloch q);
    tm: the 2 x 2 map x -> X applied to a query before interpolation."""

    def __init__(self, lat, zr, q=None, h=0.1, margin=0.6, xi=None):
        self.lat = lat
        self.q = None if q is None else np.asarray(q, float)
        self.tm = np.ascontiguousarray(np.linalg.inv(lat.F))
        margin = margin * max(1.0, np.linalg.norm(self.tm, 2))
        X = lat.ext0[0] + margin
        Y = lat.ext0[1] + margin
        z0, z1 = zr[0] - 3 * h, zr[1] + 3 * h
        self.h = h
        self.x0 = np.array([-X - h, -Y - h, z0])
        n = np.ceil((np.array([2 * X, 2 * Y, z1 - z0]) + 2 * h) / h).astype(int) + 2
        self.n = n
        gx = self.x0[0] + h * np.arange(n[0])
        gy = self.x0[1] + h * np.arange(n[1])
        gz = self.x0[2] + h * np.arange(n[2])
        P = np.stack(np.meshgrid(gx, gy, gz, indexing="ij"), -1).reshape(-1, 3)
        P[:, :2] = P[:, :2] @ lat.F.T
        G, g = ewald(lat, P, q=q, xi=xi)
        r = np.linalg.norm(P, axis=1)
        small = r < 1e-12
        r = np.where(small, 1.0, r)
        G = G - np.where(small, 0.0, 1 / (4 * np.pi * r))
        g = g + np.where(small[:, None], 0.0, P / (4 * np.pi * r[:, None] ** 3))
        if np.any(small):  # d = 0 exactly: limit of G_reg (smooth) from neighbours
            raise ValueError("table grid hits d = 0; shift the box")
        self.data = np.concatenate([G[None], g.T]).reshape((4,) + tuple(n))
        self.zr = (z0 + 2 * h, z1 - 2 * h)

    def __call__(self, d):
        d = np.atleast_2d(d)
        out = np.zeros((len(d), 4), self.data.dtype)
        _interp_many(self.data, self.x0, self.h, self.tm, d, out)
        return out


@nb.njit(cache=True, inline="always")
def _lag4(t):
    # cubic Lagrange weights at nodes -1, 0, 1, 2 for 0 <= t < 1
    return ((-t * (t - 1) * (t - 2)) / 6.0, ((t + 1) * (t - 1) * (t - 2)) / 2.0,
            (-(t + 1) * t * (t - 2)) / 2.0, ((t + 1) * t * (t - 1)) / 6.0)


@nb.njit(cache=True)
def interp4(data, x0, h, tm, dx, dy, dz, out):
    """Interpolate the 4 tables at one point into out[0:4]."""
    fx = (tm[0, 0] * dx + tm[0, 1] * dy - x0[0]) / h
    fy = (tm[1, 0] * dx + tm[1, 1] * dy - x0[1]) / h
    fz = (dz - x0[2]) / h
    ix = int(np.floor(fx))
    iy = int(np.floor(fy))
    iz = int(np.floor(fz))
    wx = _lag4(fx - ix)
    wy = _lag4(fy - iy)
    wz = _lag4(fz - iz)
    for c in range(4):
        out[c] = 0.0
    for a in range(4):
        for b in range(4):
            wab = wx[a] * wy[b]
            for e in range(4):
                w = wab * wz[e]
                i, j, k = ix - 1 + a, iy - 1 + b, iz - 1 + e
                for c in range(4):
                    out[c] += w * data[c, i, j, k]


@nb.njit(cache=True)
def _interp_many(data, x0, h, tm, d, out):
    tmp = np.zeros(4, data.dtype)
    for m in range(d.shape[0]):
        interp4(data, x0, h, tm, d[m, 0], d[m, 1], d[m, 2], tmp)
        for c in range(4):
            out[m, c] = tmp[c]
