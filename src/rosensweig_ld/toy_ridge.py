"""Ridge (stripe) crystal of the conserved toy model: a 2D smectic of surface waves.

Same functional as toy_hex: F = 1/2 <zeta L zeta> - (gam/3) <zeta^3> + (g4/4) <zeta^4>,
L(k) = 1 + k^2 - 2 (1 + eps)|k|, units rho = g = sigma = 1.  The static ridge
zeta_0(x) has period 2 pi / kp and is uniform along y.  Bloch modes carry
q = (qx, qy) on the plane waves q + n kp x_hat, |n| <= M.

One phase u (displacement along x), so the phase energy is smectic:

    f = 1/2 B (d_x u)^2 + 1/2 T (d_y u)^2 + 1/2 K (d_y^2 u)^2,
    B = L'' kp^2 R^2 (= 2 sigma kp^2 R^2),  T = kp f'(kp),  K = B / (4 kp^2),
    m = 2 rho kp R^2 / (G0(kp)/kp) -> 2 rho kp R^2 (deep),

(zeta_0 ~ 2 R cos(kp x); f(k) the static free energy per area).  Hence
    omega^2 = c^2 qx^2,  c^2 = B/m = L'' G0(kp)/(2 rho) = sigma kp/rho,
    omega^2 = (T/m) qy^2 + qy^4 / (4 kp)   (T = 0 at the stress-free kp*).
"""
import numpy as np


def L_flat(k, eps):
    return 1 + k**2 - 2 * (1 + eps) * k


def solve_static(kp, eps, gam, g4=1.0, N=32, tol=1e-13, maxit=60):
    """Even ridge with mean zero by Newton on N points per period."""
    n = np.fft.fftfreq(N, 1.0 / N)
    Lh = L_flat(np.abs(n) * kp, eps)
    Lmat = np.real(np.fft.ifft(Lh[None, :] * np.fft.fft(np.eye(N), axis=1), axis=1)).T
    L0 = L_flat(kp, eps)
    R0 = np.sqrt(max(-L0, 1e-6) / (3 * g4))   # R^2 = -L/(3 g4) for gam = 0
    x = 2 * np.pi * np.arange(N) / N
    z = 2 * R0 * np.cos(x)
    res = np.inf
    for it in range(maxit):
        r = Lmat @ z - gam * z**2 + g4 * z**3
        r -= r.mean()
        res = np.abs(r).max()
        if res < tol:
            break
        J = Lmat + np.diag(-2 * gam * z + 3 * g4 * z**2)
        J = J - J.mean(0, keepdims=True)
        A = np.vstack([J, np.ones(N)])
        z = z + np.linalg.lstsq(A, np.concatenate([-r, [0.0]]), rcond=1e-12)[0]
        z = 0.5 * (z + np.roll(z[::-1], 1))          # zeta(x) = zeta(-x)
    zh = np.fft.fft(z) / N
    f = np.mean(0.5 * z * (Lmat @ z) - gam / 3 * z**3 + g4 / 4 * z**4)
    return dict(z=z, zh=zh, f=f, R=abs(zh[1]), res=res, it=it, N=N, kp=kp, eps=eps, gam=gam, g4=g4)


def free_energy(k, eps, gam, g4=1.0, N=32):
    return solve_static(k, eps, gam, g4, N)["f"]


def stress_free_kp(eps, gam, g4=1.0, N=32, half_width=0.01, n=9):
    ks = (1 + eps) + np.linspace(-half_width, half_width, n)
    c = np.polyfit(ks, [free_energy(k, eps, gam, g4, N) for k in ks], 4)
    r = np.roots(np.polyder(c))
    r = r[np.abs(r.imag) < 1e-12].real
    return r[np.argmin(np.abs(r - (1 + eps)))]


def bloch(st, q, M=10):
    """U'' on q + n kp x_hat, the wavenumbers |q + G|, G_x, and zeta_0's coefficients."""
    N, kp, eps, gam, g4 = (st[k] for k in ("N", "kp", "eps", "gam", "g4"))
    z = st["z"]
    Vh = np.fft.fft(-2 * gam * z + 3 * g4 * z**2) / N
    n = np.arange(-M, M + 1)
    gx = n * kp
    kk = np.hypot(q[0] + gx, q[1])
    H = np.diag(L_flat(kk, eps)) + Vh[(n[:, None] - n[None, :]) % N].real
    return H, kk, gx, st["zh"][n % N]


def phase_mode(st, q, M=10, nmodes=4):
    """Inviscid mode with the largest phase weight: w^2, stiffness <c,U''c>/|u|^2,
    mass <c, c/|k|>/|u|^2 and the phase weight."""
    H, kk, gx, zB = bloch(st, q, M)
    S = np.sqrt(kk)
    w2, W = np.linalg.eigh(S[:, None] * H * S[None, :])
    best = None
    d = 1j * gx * zB
    for j in range(nmodes):
        c = S * W[:, j]
        u = -np.vdot(d, c) / np.vdot(d, d).real
        wt = abs(u) ** 2 * np.vdot(d, d).real / np.vdot(c, c).real
        rec = dict(w2=w2[j], phase_weight=wt, stiffness=(c @ H @ c) / abs(u) ** 2,
                   mass=np.sum(c**2 / kk) / abs(u) ** 2)
        if best is None or wt > best["phase_weight"]:
            best = rec
    return best
