"""Conserved toy model of the hexagonal crystal (plan, stage 3, item 1).

    F[zeta] = 1/2 <zeta L zeta> - (gam/3) <zeta^3> + (g4/4) <zeta^4>,
    L(k) = 1 + k^2 - 2 (1 + eps) |k|            (units rho = g = sigma = 1)

Dynamics, all linearised about a static hexagon zeta_0 with Bloch wavevector q:

    inviscid      rho w^2 zeta = |k| U'' zeta                 (Hamiltonian, G0 = |k|)
    relaxational  d_t zeta = -Gamma(k) U'' zeta               (overdamped limit)
    viscous       [U'' + Z(|k|, w)] zeta = 0                  (flat deep-layer impedance)

U'' = L + V(x),  V = -2 gam zeta_0 + 3 g4 zeta_0^2.  The magnetic details are absent on
purpose: the model tests only the reduction of the field theory to elasticity
(I-1)-(I-3), the phase-diffusion limit and the viscous crossover (I-5).

Static solutions live on the primitive hexagonal cell, sampled on an N x N grid in
the coordinates of the real-space basis (a_i . b_j = 2 pi delta_ij), so that the
plain 2D FFT index (n1, n2) is the reciprocal vector n1 b1 + n2 b2,
b1 = kp (1, 0), b2 = kp (-1/2, sqrt3/2).  Bloch problems use the plane waves
|n1|, |n2| <= M.
"""
import numpy as np

from .viscous import impedance, impedance_domega

S3 = np.sqrt(3.0)


def L_flat(k, eps):
    return 1 + k**2 - 2 * (1 + eps) * k


def _recip(kp, N):
    n = np.fft.fftfreq(N, 1.0 / N).astype(int)
    n1, n2 = np.meshgrid(n, n, indexing="ij")
    return n1 * kp - 0.5 * n2 * kp, n2 * kp * S3 / 2


def solve_static(kp, eps, gam, g4=1.0, N=36, tol=1e-12, maxit=50):
    """Hexagon (spike up for gam > 0) with mean zero, by Newton on the grid.

    Inversion symmetry zeta(x) = zeta(-x) is imposed after every step; it removes
    the two translation zero modes.  Returns a dict with the field, its Fourier
    coefficients, the free energy per area f, and R = mean |zeta_G| on the first shell.
    """
    Gx, Gy = _recip(kp, N)
    K = np.hypot(Gx, Gy)
    Lh = L_flat(K, eps)
    E = np.eye(N * N).reshape(N * N, N, N)
    Lmat = np.real(np.fft.ifft2(Lh * np.fft.fft2(E, axes=(1, 2)), axes=(1, 2)))
    Lmat = Lmat.reshape(N * N, N * N).T
    L0 = L_flat(kp, eps)
    R0 = (12 * gam + np.sqrt(max(144 * gam**2 - 2160 * g4 * L0, 0.0))) / (180 * g4)
    s = np.arange(N) / N
    S1, S2 = np.meshgrid(s, s, indexing="ij")
    z = 2 * R0 * (np.cos(2 * np.pi * S1) + np.cos(2 * np.pi * S2) + np.cos(2 * np.pi * (S1 + S2)))
    z = z.ravel()
    res = np.inf
    for it in range(maxit):
        r = Lmat @ z - gam * z**2 + g4 * z**3
        r -= r.mean()
        res = np.abs(r).max()
        if res < tol:
            break
        J = Lmat + np.diag(-2 * gam * z + 3 * g4 * z**2)
        J = J - J.mean(0, keepdims=True)
        A = np.vstack([J, np.ones(N * N)])
        dz = np.linalg.lstsq(A, np.concatenate([-r, [0.0]]), rcond=1e-10)[0]
        z = (z + dz).reshape(N, N)
        z = 0.5 * (z + np.roll(np.flip(z, (0, 1)), 1, (0, 1)))
        z = z.ravel()
    zz = z.reshape(N, N)
    f = np.mean(0.5 * z * (Lmat @ z) - gam / 3 * z**3 + g4 / 4 * z**4)
    zh = np.fft.fft2(zz) / N**2
    shell = np.isclose(K, kp)
    return dict(z=zz, zh=zh, f=f, R=np.abs(zh[shell]).mean(), res=res, it=it,
                N=N, kp=kp, eps=eps, gam=gam, g4=g4)


def stress_free_kp(eps, gam, g4=1.0, N=36, half_width=0.01, n=7):
    """Lattice wavenumber minimising the free energy per area (no pre-stress)."""
    ks = (1 + eps) + np.linspace(-half_width, half_width, n)
    fs = [solve_static(k, eps, gam, g4, N)["f"] for k in ks]
    c = np.polyfit(ks, fs, 4)
    r = np.roots(np.polyder(c))
    r = r[np.abs(r.imag) < 1e-12].real
    return r[np.argmin(np.abs(r - (1 + eps)))]


def bloch_blocks(st, q, M=8):
    """U'' in the plane-wave basis q + G, |n1|, |n2| <= M (real symmetric)."""
    N, kp, eps, gam, g4 = (st[k] for k in ("N", "kp", "eps", "gam", "g4"))
    z = st["z"]
    Vh = np.fft.fft2(-2 * gam * z + 3 * g4 * z**2) / N**2
    m = np.arange(-M, M + 1)
    a, b = np.meshgrid(m, m, indexing="ij")
    a, b = a.ravel(), b.ravel()
    gx, gy = a * kp - 0.5 * b * kp, b * kp * S3 / 2
    kk = np.hypot(q[0] + gx, q[1] + gy)
    H = np.diag(L_flat(kk, eps)) + Vh[(a[:, None] - a[None, :]) % N, (b[:, None] - b[None, :]) % N].real
    zB = st["zh"][a % N, b % N]
    return H, kk, gx, gy, zB


def phase_projection(c, gx, gy, zB):
    """Displacement u of the mode c (projection on -u . grad zeta_0) and the weight of
    the pure phase mode in c."""
    u = []
    for G in (gx, gy):
        d = 1j * G * zB
        u.append(-np.vdot(d, c) / np.vdot(d, d).real)
    u = np.array(u)
    ph = u[0] * 1j * gx * zB + u[1] * 1j * gy * zB
    return u, np.sum(np.abs(ph) ** 2) / np.sum(np.abs(c) ** 2)


def _split_TL(modes, e):
    t = np.array([-e[1], e[0]])
    out = {}
    for d in sorted(modes, key=lambda d: -d["phase_weight"])[:2]:
        out["L" if abs(e @ d["u"]) > abs(t @ d["u"]) else "T"] = d
    return out


def inviscid_phonons(st, q, M=8, nmodes=6):
    """Acoustic modes at Bloch q: w^2, displacement, stiffness <c,U''c>/|u|^2 and
    mass <c,c/|k|>/|u|^2 (divide the stiffness by q^2 for the elastic constant)."""
    q = np.asarray(q, float)
    H, kk, gx, gy, zB = bloch_blocks(st, q, M)
    S = np.sqrt(kk)
    w2, W = np.linalg.eigh(S[:, None] * H * S[None, :])
    modes = []
    for j in range(nmodes):
        c = S * W[:, j]
        u, wt = phase_projection(c, gx, gy, zB)
        ua = np.sum(np.abs(u) ** 2)
        modes.append(dict(w2=w2[j], u=u, phase_weight=wt,
                          stiffness=(c @ H @ c) / ua, mass=np.sum(c**2 / kk) / ua))
    return _split_TL(modes, q / np.linalg.norm(q))


def relaxational_phonons(st, q, mobility, M=8, nmodes=6):
    """Slowest phase modes of d_t zeta = -Gamma(k) U'' zeta: rate s, friction <c,c/Gamma>/|u|^2."""
    q = np.asarray(q, float)
    H, kk, gx, gy, zB = bloch_blocks(st, q, M)
    Gam = mobility(kk)
    S = np.sqrt(Gam)
    s, W = np.linalg.eigh(S[:, None] * H * S[None, :])
    modes = []
    for j in range(nmodes):
        c = S * W[:, j]
        u, wt = phase_projection(c, gx, gy, zB)
        ua = np.sum(np.abs(u) ** 2)
        modes.append(dict(rate=s[j], u=u, phase_weight=wt, friction=np.sum(c**2 / Gam) / ua))
    return _split_TL(modes, q / np.linalg.norm(q))


def viscous_root(st, q, nu, omega0, pol, M=8, tol=1e-12, maxit=60):
    """Complex w of a phase mode with [U'' + Z(|k|, w)] c = 0, by Newton on the
    eigenvalue of the complex-symmetric matrix that belongs to the phase mode of
    polarisation pol ('T' or 'L') nearest to zero.  Starts from omega0."""
    q = np.asarray(q, float)
    e = q / np.linalg.norm(q)
    t = np.array([-e[1], e[0]])
    H, kk, gx, gy, zB = bloch_blocks(st, q, M)
    om = complex(omega0)
    for it in range(maxit):
        A = H + np.diag(impedance(kk, om, nu))
        lam, X = np.linalg.eig(A)
        best, score = None, -1.0
        for j in np.argsort(np.abs(lam))[:8]:
            x = X[:, j]
            u, wt = phase_projection(x, gx, gy, zB)
            if wt < 0.5:
                continue
            isL = abs(e @ u) > abs(t @ u)
            if (pol == "L") != isL:
                continue
            sc = wt / (1 + abs(lam[j]))
            if sc > score:
                best, score = j, sc
        if best is None:
            raise RuntimeError("phase mode not found")
        x = X[:, best]
        dlam = np.sum(x * x * impedance_domega(kk, om, nu)) / np.sum(x * x)
        step = lam[best] / dlam
        om -= step
        if abs(step) < tol * max(1.0, abs(om)):
            break
    u, wt = phase_projection(x, gx, gy, zB)
    return om, wt, it
