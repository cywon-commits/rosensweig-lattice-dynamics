"""Collocation assembly of the single- and double-layer matrices on a periodic P2 surface.

    S[i, j] = int_S G_p(x_i - y) N_j(y) dS_y
    D[i, j] = int_S d/dn_y G_p(x_i - y) N_j(y) dS_y      (n = upward unit normal)

G_p = G0 + G_reg (green.py). The smooth G_reg part is integrated with the standard rule on
every element. The free-space part G0 of the nearest image is integrated
  - with the standard rule when the target is far from the element (distance > eta x radius),
  - by recursive subdivision of the reference triangle when it is near,
  - by Duffy (collapsed-square) rules on sub-triangles with apex at the target when the
    target is a node of the element (weakly singular).
For each (target, element) pair the target is moved by the lattice vector that brings it
closest to the element, so the element's own (unwrapped) coordinates are used throughout.
"""

import numpy as np
import numba as nb

from .green import interp4

FOUR_PI = 4.0 * np.pi


def gauss01(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return (x + 1) / 2, w / 2


def tri_rule(n):
    """Collapsed Gauss rule on the reference triangle (0,0),(1,0),(0,1); exact to degree 2n-1."""
    s, ws = gauss01(n)
    U = np.repeat(s, n)
    V = (1 - np.repeat(s, n)) * np.tile(s, n)
    W = np.repeat(ws, n) * np.tile(ws, n) * (1 - np.repeat(s, n))
    return U, V, W


@nb.njit(cache=True, inline="always")
def _shape(u, v, N, Nu, Nv):
    w = 1.0 - u - v
    N[0] = w * (2 * w - 1); N[1] = u * (2 * u - 1); N[2] = v * (2 * v - 1)
    N[3] = 4 * w * u; N[4] = 4 * u * v; N[5] = 4 * v * w
    Nu[0] = -(4 * w - 1); Nu[1] = 4 * u - 1; Nu[2] = 0.0
    Nu[3] = 4 * (w - u); Nu[4] = 4 * v; Nu[5] = -4 * v
    Nv[0] = -(4 * w - 1); Nv[1] = 0.0; Nv[2] = 4 * v - 1
    Nv[3] = -4 * u; Nv[4] = 4 * u; Nv[5] = 4 * (w - v)


@nb.njit(cache=True)
def _point(Xe, ge, u, v, N, Nu, Nv, y, nv):
    """Position y and unnormalised normal nv at reference point (u, v) of an element.

    Xe: 6 x 2 horizontal node coordinates (straight-sided: x, y linear in u, v);
    ge: geometry record [cx, cy, scale, c_0 .. c_K-1] of the polynomial graph
    z = sum_k c_k xi^i eta^j, (xi, eta) = (xy - c) / scale, powers in PW."""
    _shape(u, v, N, Nu, Nv)
    ax = Xe[1, 0] - Xe[0, 0]; ay = Xe[1, 1] - Xe[0, 1]
    bx = Xe[2, 0] - Xe[0, 0]; by = Xe[2, 1] - Xe[0, 1]
    y[0] = Xe[0, 0] + u * ax + v * bx
    y[1] = Xe[0, 1] + u * ay + v * by
    J2 = ax * by - ay * bx
    sc = ge[2]
    xi = (y[0] - ge[0]) / sc
    et = (y[1] - ge[1]) / sc
    # degree-4 monomials in the order of POWERS4: (i, j), i = 0..4, j = 0..4-i
    z = 0.0; zx = 0.0; zy = 0.0
    k = 3
    for i in range(5):
        for j in range(5 - i):
            c = ge[k]
            z += c * xi ** i * et ** j
            if i > 0:
                zx += c * i * xi ** (i - 1) * et ** j
            if j > 0:
                zy += c * j * xi ** i * et ** (j - 1)
            k += 1
    y[2] = z
    zx /= sc; zy /= sc
    nv[0] = -zx * J2
    nv[1] = -zy * J2
    nv[2] = J2


@nb.njit(cache=True)
def _acc(Xe, ge, u, v, w, t, g0, reg, tab, x0, h, tm, Srow, Drow, dofs, N, Nu, Nv, y, nv, tmp):
    """Add the contribution of one quadrature point to the target's rows."""
    _point(Xe, ge, u, v, N, Nu, Nv, y, nv)
    d0 = t[0] - y[0]; d1 = t[1] - y[1]; d2 = t[2] - y[2]
    J = np.sqrt(nv[0] ** 2 + nv[1] ** 2 + nv[2] ** 2)
    sk = 0.0
    dk = 0.0
    if g0:
        r = np.sqrt(d0 * d0 + d1 * d1 + d2 * d2)
        sk += 1.0 / (FOUR_PI * r)
        dk += (nv[0] * d0 + nv[1] * d1 + nv[2] * d2) / (FOUR_PI * r * r * r)
    if reg:
        interp4(tab, x0, h, tm, d0, d1, d2, tmp)
        sk += tmp[0]
        dk -= nv[0] * tmp[1] + nv[1] * tmp[2] + nv[2] * tmp[3]
    for a in range(6):
        Srow[dofs[a]] += w * J * N[a] * sk
        Drow[dofs[a]] += w * N[a] * dk


@nb.njit(cache=True)
def _acc_q(Xe, ge, u, v, w, t, g0, reg, tab, x0, h, tm, Srow, Drow, dofs, N, Nu, Nv, y, nv, tmp, qx, qy):
    """Bloch version of _acc. For Bloch densities sigma = exp(i q.y) s(y), the periodic part
    of the layer potentials has the kernels exp(-i q.d) G_q(d) (single layer) and
    exp(-i q.d) dG_q/dn_y (double layer), d = x - y; tab is the (complex) G_reg table at q."""
    _point(Xe, ge, u, v, N, Nu, Nv, y, nv)
    d0 = t[0] - y[0]; d1 = t[1] - y[1]; d2 = t[2] - y[2]
    J = np.sqrt(nv[0] ** 2 + nv[1] ** 2 + nv[2] ** 2)
    sk = 0.0 + 0.0j
    dk = 0.0 + 0.0j
    if g0:
        r = np.sqrt(d0 * d0 + d1 * d1 + d2 * d2)
        sk += 1.0 / (FOUR_PI * r)
        dk += (nv[0] * d0 + nv[1] * d1 + nv[2] * d2) / (FOUR_PI * r * r * r)
    if reg:
        interp4(tab, x0, h, tm, d0, d1, d2, tmp)
        sk += tmp[0]
        dk -= nv[0] * tmp[1] + nv[1] * tmp[2] + nv[2] * tmp[3]
    ph = np.exp(-1j * (qx * d0 + qy * d1))
    dk = ph * dk
    sk = ph * sk
    for a in range(6):
        Srow[dofs[a]] += w * J * N[a] * sk
        Drow[dofs[a]] += w * N[a] * dk


@nb.njit(cache=True)
def _sub(Xe, ge, p, N, Nu, Nv, y, nv, c, t):
    """Centroid c, radius of sub-triangle p (3 x 2 reference corners); returns (radius, dist)."""
    _point(Xe, ge, (p[0, 0] + p[1, 0] + p[2, 0]) / 3, (p[0, 1] + p[1, 1] + p[2, 1]) / 3, N, Nu, Nv, c, nv)
    rad = 0.0
    for k in range(3):
        _point(Xe, ge, p[k, 0], p[k, 1], N, Nu, Nv, y, nv)
        rr = np.sqrt((y[0] - c[0]) ** 2 + (y[1] - c[1]) ** 2 + (y[2] - c[2]) ** 2)
        rad = max(rad, rr)
    dist = np.sqrt((t[0] - c[0]) ** 2 + (t[1] - c[1]) ** 2 + (t[2] - c[2]) ** 2)
    return rad, dist


@nb.njit(cache=True, parallel=True)
def assemble(tgt, tid, Ncol, X, GE, dof, cen, rad, A, Ainv, tab, x0, h, tm, RU, RV, RW, DS, DW,
             eta, maxdepth, RRU, RRV, RRW):
    """S, D (Nt x Ncol). tgt: Nt x 3 targets, tid: their dof indices (self detection); X: Ne x 6 x 3 elements (local coordinates);
    dof: Ne x 6; cen/rad: element centroid (Ne x 3) and radius; A: lattice rows a1, a2;
    GE: Ne x (3 + K) polynomial geometry records (see _point);
    (RU, RV, RW): standard triangle rule; (DS, DW): Gauss rule on [0, 1] for Duffy;
    (RRU, RRV, RRW): rule for the smooth part G_reg (smooth on the cell scale)."""
    Nt = tgt.shape[0]
    Ne = X.shape[0]
    S = np.zeros((Nt, Ncol))
    D = np.zeros((Nt, Ncol))
    nq = RU.shape[0]
    nd = DS.shape[0]
    corners = np.array([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [0.5, 0.0], [0.5, 0.5], [0.0, 0.5]])
    for i in nb.prange(Nt):
        N = np.zeros(6); Nu = np.zeros(6); Nv = np.zeros(6)
        y = np.zeros(3); nv = np.zeros(3); c = np.zeros(3); tmp = np.zeros(4)
        t = np.zeros(3)
        stack = np.zeros((4 * maxdepth + 8, 3, 2))
        sdep = np.zeros(4 * maxdepth + 8, np.int64)
        p = np.zeros((3, 2))
        Srow = S[i]
        Drow = D[i]
        for e in range(Ne):
            Xe = X[e]
            ge = GE[e]
            de = dof[e]
            # image of the target closest to the element
            vx = tgt[i, 0] - cen[e, 0]
            vy = tgt[i, 1] - cen[e, 1]
            f0 = vx * Ainv[0, 0] + vy * Ainv[1, 0]
            f1 = vx * Ainv[0, 1] + vy * Ainv[1, 1]
            b0 = np.floor(f0 + 0.5); b1 = np.floor(f1 + 0.5)
            best = 1e300; sx = 0.0; sy = 0.0
            for m in range(-1, 2):
                for n in range(-1, 2):
                    lx = (b0 + m) * A[0, 0] + (b1 + n) * A[1, 0]
                    ly = (b0 + m) * A[0, 1] + (b1 + n) * A[1, 1]
                    rr = (vx - lx) ** 2 + (vy - ly) ** 2
                    if rr < best:
                        best = rr; sx = lx; sy = ly
            t[0] = tgt[i, 0] - sx; t[1] = tgt[i, 1] - sy; t[2] = tgt[i, 2]
            loc = -1
            for a in range(6):
                if de[a] == tid[i]:
                    loc = a
                    t[0] = Xe[a, 0]; t[1] = Xe[a, 1]; t[2] = Xe[a, 2]
            dist = np.sqrt((t[0] - cen[e, 0]) ** 2 + (t[1] - cen[e, 1]) ** 2 + (t[2] - cen[e, 2]) ** 2)
            near = dist < eta * rad[e]
            # far free-space part with the standard rule
            if loc < 0 and not near:
                for q in range(nq):
                    _acc(Xe, ge, RU[q], RV[q], RW[q], t, True, False,
                         tab, x0, h, tm, Srow, Drow, de, N, Nu, Nv, y, nv, tmp)
            # smooth periodic part G_reg with the (cheaper) smooth rule, on every element
            for q in range(RRU.shape[0]):
                _acc(Xe, ge, RRU[q], RRV[q], RRW[q], t, False, True,
                     tab, x0, h, tm, Srow, Drow, de, N, Nu, Nv, y, nv, tmp)
            if loc >= 0:
                # Duffy on the sub-triangles with apex at the target node
                nsub = 1 if loc < 3 else 2
                for k in range(nsub):
                    ax = corners[loc, 0]; ay = corners[loc, 1]
                    if loc < 3:
                        bi = (loc + 1) % 3; ci = (loc + 2) % 3
                    else:
                        e0 = loc - 3              # edge e0 -> e0+1
                        if k == 0:
                            bi = (e0 + 1) % 3; ci = (e0 + 2) % 3
                        else:
                            bi = (e0 + 2) % 3; ci = e0
                    bx = corners[bi, 0]; by = corners[bi, 1]
                    cx = corners[ci, 0]; cy = corners[ci, 1]
                    det = abs((bx - ax) * (cy - by) - (by - ay) * (cx - bx))
                    for qs in range(nd):
                        s = DS[qs]
                        for qt in range(nd):
                            tt = DS[qt]
                            u = ax + s * (bx - ax) + s * tt * (cx - bx)
                            v = ay + s * (by - ay) + s * tt * (cy - by)
                            _acc(Xe, ge, u, v, DW[qs] * DW[qt] * s * det, t, True, False,
                                 tab, x0, h, tm, Srow, Drow, de, N, Nu, Nv, y, nv, tmp)
            elif near:
                ns = 0
                stack[0, 0, 0] = 0.0; stack[0, 0, 1] = 0.0
                stack[0, 1, 0] = 1.0; stack[0, 1, 1] = 0.0
                stack[0, 2, 0] = 0.0; stack[0, 2, 1] = 1.0
                sdep[0] = 0
                ns = 1
                while ns > 0:
                    ns -= 1
                    for k in range(3):
                        p[k, 0] = stack[ns, k, 0]; p[k, 1] = stack[ns, k, 1]
                    dep = sdep[ns]
                    rd, ds = _sub(Xe, ge, p, N, Nu, Nv, y, nv, c, t)
                    if ds > eta * rd or dep >= maxdepth:
                        det = abs((p[1, 0] - p[0, 0]) * (p[2, 1] - p[0, 1]) - (p[1, 1] - p[0, 1]) * (p[2, 0] - p[0, 0]))
                        for q in range(nq):
                            u = p[0, 0] + RU[q] * (p[1, 0] - p[0, 0]) + RV[q] * (p[2, 0] - p[0, 0])
                            v = p[0, 1] + RU[q] * (p[1, 1] - p[0, 1]) + RV[q] * (p[2, 1] - p[0, 1])
                            _acc(Xe, ge, u, v, RW[q] * det, t, True, False,
                                 tab, x0, h, tm, Srow, Drow, de, N, Nu, Nv, y, nv, tmp)
                    else:
                        m01x = 0.5 * (p[0, 0] + p[1, 0]); m01y = 0.5 * (p[0, 1] + p[1, 1])
                        m12x = 0.5 * (p[1, 0] + p[2, 0]); m12y = 0.5 * (p[1, 1] + p[2, 1])
                        m20x = 0.5 * (p[2, 0] + p[0, 0]); m20y = 0.5 * (p[2, 1] + p[0, 1])
                        quads = ((p[0, 0], p[0, 1], m01x, m01y, m20x, m20y),
                                 (m01x, m01y, p[1, 0], p[1, 1], m12x, m12y),
                                 (m20x, m20y, m12x, m12y, p[2, 0], p[2, 1]),
                                 (m12x, m12y, m20x, m20y, m01x, m01y))
                        for qq in quads:
                            stack[ns, 0, 0] = qq[0]; stack[ns, 0, 1] = qq[1]
                            stack[ns, 1, 0] = qq[2]; stack[ns, 1, 1] = qq[3]
                            stack[ns, 2, 0] = qq[4]; stack[ns, 2, 1] = qq[5]
                            sdep[ns] = dep + 1
                            ns += 1
    return S, D


@nb.njit(cache=True, parallel=True)
def assemble_q(tgt, tid, Ncol, X, GE, dof, cen, rad, A, Ainv, tab, x0, h, tm, RU, RV, RW, DS, DW,
               eta, maxdepth, RRU, RRV, RRW, qv):
    """Bloch version of `assemble` (complex S, D on the periodic parts of Bloch functions at
    wavevector qv, tab the complex G_reg table at qv). S, D (Nt x Ncol). tgt: Nt x 3 targets, tid: their dof indices (self detection); X: Ne x 6 x 3 elements (local coordinates);
    dof: Ne x 6; cen/rad: element centroid (Ne x 3) and radius; A: lattice rows a1, a2;
    GE: Ne x (3 + K) polynomial geometry records (see _point);
    (RU, RV, RW): standard triangle rule; (DS, DW): Gauss rule on [0, 1] for Duffy;
    (RRU, RRV, RRW): rule for the smooth part G_reg (smooth on the cell scale)."""
    Nt = tgt.shape[0]
    Ne = X.shape[0]
    S = np.zeros((Nt, Ncol), np.complex128)
    D = np.zeros((Nt, Ncol), np.complex128)
    qx = qv[0]
    qy = qv[1]
    nq = RU.shape[0]
    nd = DS.shape[0]
    corners = np.array([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [0.5, 0.0], [0.5, 0.5], [0.0, 0.5]])
    for i in nb.prange(Nt):
        N = np.zeros(6); Nu = np.zeros(6); Nv = np.zeros(6)
        y = np.zeros(3); nv = np.zeros(3); c = np.zeros(3); tmp = np.zeros(4, np.complex128)
        t = np.zeros(3)
        stack = np.zeros((4 * maxdepth + 8, 3, 2))
        sdep = np.zeros(4 * maxdepth + 8, np.int64)
        p = np.zeros((3, 2))
        Srow = S[i]
        Drow = D[i]
        for e in range(Ne):
            Xe = X[e]
            ge = GE[e]
            de = dof[e]
            # image of the target closest to the element
            vx = tgt[i, 0] - cen[e, 0]
            vy = tgt[i, 1] - cen[e, 1]
            f0 = vx * Ainv[0, 0] + vy * Ainv[1, 0]
            f1 = vx * Ainv[0, 1] + vy * Ainv[1, 1]
            b0 = np.floor(f0 + 0.5); b1 = np.floor(f1 + 0.5)
            best = 1e300; sx = 0.0; sy = 0.0
            for m in range(-1, 2):
                for n in range(-1, 2):
                    lx = (b0 + m) * A[0, 0] + (b1 + n) * A[1, 0]
                    ly = (b0 + m) * A[0, 1] + (b1 + n) * A[1, 1]
                    rr = (vx - lx) ** 2 + (vy - ly) ** 2
                    if rr < best:
                        best = rr; sx = lx; sy = ly
            t[0] = tgt[i, 0] - sx; t[1] = tgt[i, 1] - sy; t[2] = tgt[i, 2]
            loc = -1
            for a in range(6):
                if de[a] == tid[i]:
                    loc = a
                    t[0] = Xe[a, 0]; t[1] = Xe[a, 1]; t[2] = Xe[a, 2]
            dist = np.sqrt((t[0] - cen[e, 0]) ** 2 + (t[1] - cen[e, 1]) ** 2 + (t[2] - cen[e, 2]) ** 2)
            near = dist < eta * rad[e]
            # far free-space part with the standard rule
            if loc < 0 and not near:
                for q in range(nq):
                    _acc_q(Xe, ge, RU[q], RV[q], RW[q], t, True, False,
                         tab, x0, h, tm, Srow, Drow, de, N, Nu, Nv, y, nv, tmp, qx, qy)
            # smooth periodic part G_reg with the (cheaper) smooth rule, on every element
            for q in range(RRU.shape[0]):
                _acc_q(Xe, ge, RRU[q], RRV[q], RRW[q], t, False, True,
                     tab, x0, h, tm, Srow, Drow, de, N, Nu, Nv, y, nv, tmp, qx, qy)
            if loc >= 0:
                # Duffy on the sub-triangles with apex at the target node
                nsub = 1 if loc < 3 else 2
                for k in range(nsub):
                    ax = corners[loc, 0]; ay = corners[loc, 1]
                    if loc < 3:
                        bi = (loc + 1) % 3; ci = (loc + 2) % 3
                    else:
                        e0 = loc - 3              # edge e0 -> e0+1
                        if k == 0:
                            bi = (e0 + 1) % 3; ci = (e0 + 2) % 3
                        else:
                            bi = (e0 + 2) % 3; ci = e0
                    bx = corners[bi, 0]; by = corners[bi, 1]
                    cx = corners[ci, 0]; cy = corners[ci, 1]
                    det = abs((bx - ax) * (cy - by) - (by - ay) * (cx - bx))
                    for qs in range(nd):
                        s = DS[qs]
                        for qt in range(nd):
                            tt = DS[qt]
                            u = ax + s * (bx - ax) + s * tt * (cx - bx)
                            v = ay + s * (by - ay) + s * tt * (cy - by)
                            _acc_q(Xe, ge, u, v, DW[qs] * DW[qt] * s * det, t, True, False,
                                 tab, x0, h, tm, Srow, Drow, de, N, Nu, Nv, y, nv, tmp, qx, qy)
            elif near:
                ns = 0
                stack[0, 0, 0] = 0.0; stack[0, 0, 1] = 0.0
                stack[0, 1, 0] = 1.0; stack[0, 1, 1] = 0.0
                stack[0, 2, 0] = 0.0; stack[0, 2, 1] = 1.0
                sdep[0] = 0
                ns = 1
                while ns > 0:
                    ns -= 1
                    for k in range(3):
                        p[k, 0] = stack[ns, k, 0]; p[k, 1] = stack[ns, k, 1]
                    dep = sdep[ns]
                    rd, ds = _sub(Xe, ge, p, N, Nu, Nv, y, nv, c, t)
                    if ds > eta * rd or dep >= maxdepth:
                        det = abs((p[1, 0] - p[0, 0]) * (p[2, 1] - p[0, 1]) - (p[1, 1] - p[0, 1]) * (p[2, 0] - p[0, 0]))
                        for q in range(nq):
                            u = p[0, 0] + RU[q] * (p[1, 0] - p[0, 0]) + RV[q] * (p[2, 0] - p[0, 0])
                            v = p[0, 1] + RU[q] * (p[1, 1] - p[0, 1]) + RV[q] * (p[2, 1] - p[0, 1])
                            _acc_q(Xe, ge, u, v, RW[q] * det, t, True, False,
                                 tab, x0, h, tm, Srow, Drow, de, N, Nu, Nv, y, nv, tmp, qx, qy)
                    else:
                        m01x = 0.5 * (p[0, 0] + p[1, 0]); m01y = 0.5 * (p[0, 1] + p[1, 1])
                        m12x = 0.5 * (p[1, 0] + p[2, 0]); m12y = 0.5 * (p[1, 1] + p[2, 1])
                        m20x = 0.5 * (p[2, 0] + p[0, 0]); m20y = 0.5 * (p[2, 1] + p[0, 1])
                        quads = ((p[0, 0], p[0, 1], m01x, m01y, m20x, m20y),
                                 (m01x, m01y, p[1, 0], p[1, 1], m12x, m12y),
                                 (m20x, m20y, m12x, m12y, p[2, 0], p[2, 1]),
                                 (m12x, m12y, m20x, m20y, m01x, m01y))
                        for qq in quads:
                            stack[ns, 0, 0] = qq[0]; stack[ns, 0, 1] = qq[1]
                            stack[ns, 1, 0] = qq[2]; stack[ns, 1, 1] = qq[3]
                            stack[ns, 2, 0] = qq[4]; stack[ns, 2, 1] = qq[5]
                            sdep[ns] = dep + 1
                            ns += 1
    return S, D


@nb.njit(cache=True)
def surface_weights(X, GE, dof, Nt, RU, RV, RW):
    """w[j] = int_S N_j dS (and the unit normals are not needed here)."""
    w = np.zeros(Nt)
    N = np.zeros(6); Nu = np.zeros(6); Nv = np.zeros(6); y = np.zeros(3); nv = np.zeros(3)
    for e in range(X.shape[0]):
        for q in range(RU.shape[0]):
            _point(X[e], GE[e], RU[q], RV[q], N, Nu, Nv, y, nv)
            J = np.sqrt(nv[0] ** 2 + nv[1] ** 2 + nv[2] ** 2)
            for a in range(6):
                w[dof[e, a]] += RW[q] * J * N[a]
    return w
