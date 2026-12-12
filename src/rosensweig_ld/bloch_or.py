"""O(R) Bloch problem for surface waves on a weak static pattern.

Linearized dynamics: omega^2 dzeta = rho^{-1} G(zeta0) U''[zeta0] dzeta, with
G = G0 + G1 (Craig-Sulem, <k|G1|k'> = (k.k' - |k||k'|) zeta0_hat(k - k'))
and U'' = L + W, W_kk' = 3 * beta * A_m * S(-k, k - k', k') * zeta0_hat(k - k').
"""

import numpy as np

from .model import RHO, G, KC, L, A_m, S_vertex


def bloch_matrix_1d(q, R, eps, beta_val, N=15):
    """Plane-wave matrix for ridges zeta0 = 2R cos(kc x) at Bloch wavenumber q."""
    ks = q + KC * np.arange(-N, N + 1)
    n = len(ks)
    Gm = np.zeros((n, n))
    U = np.zeros((n, n))
    am = A_m(eps)
    for i, k in enumerate(ks):
        Gm[i, i] = abs(k)
        U[i, i] = L(k, eps)
        for j, kp in enumerate(ks):
            if abs(abs(k - kp) - KC) < 1e-9:  # zeta0_hat(+-kc) = R
                Gm[i, j] += (k * kp - abs(k) * abs(kp)) * R
                U[i, j] += 3 * am * beta_val * S_vertex(-k, k - kp, kp) * R
    return Gm @ U / RHO


def bloch_matrix_hex(q, R, eps, beta_val, theta=(0.0, 0.0, 0.0), nsh=4):
    """Plane-wave matrix for hexagons zeta0 = sum_j 2R cos(G_j.x + theta_j).

    G_1 = kc(1, 0), G_2 = kc(-1/2, sqrt3/2), G_3 = -G_1 - G_2; the triad phase
    Theta = theta_1 + theta_2 + theta_3. Basis: q + m b1 + n b2, |m|,|n| <= nsh.
    """
    q = np.asarray(q, dtype=float)
    b1 = KC * np.array([1.0, 0.0])
    b2 = KC * np.array([-0.5, np.sqrt(3) / 2])
    G3 = -b1 - b2
    first = {}
    for Gv, th in ((b1, theta[0]), (b2, theta[1]), (G3, theta[2])):
        first[tuple(np.round(Gv, 9))] = R * np.exp(1j * th)
        first[tuple(np.round(-Gv, 9))] = R * np.exp(-1j * th)
    Gs = [m * b1 + n * b2 for m in range(-nsh, nsh + 1) for n in range(-nsh, nsh + 1)]
    ks = [q + Gv for Gv in Gs]
    n = len(ks)
    Gm = np.zeros((n, n), complex)
    U = np.zeros((n, n), complex)
    am = A_m(eps)
    for i, k in enumerate(ks):
        nk = np.linalg.norm(k)
        Gm[i, i] = nk
        U[i, i] = L(nk, eps)
        for j, kp in enumerate(ks):
            d = tuple(np.round(k - kp, 9))
            if d in first:
                z = first[d]
                Gm[i, j] += (k @ kp - nk * np.linalg.norm(kp)) * z
                U[i, j] += 3 * am * beta_val * S_vertex(-k, k - kp, kp) * z
    return Gm @ U / RHO


def gap_1d_prediction(R, eps, beta_val):
    """Bragg gap in omega^2 at q = kc/2: g kc^2 R [1/4 - eps + beta (1 + eps)]."""
    return G * KC**2 * R * (0.25 - eps + beta_val * (1.0 + eps))


def t_K_prediction(R, eps, beta_val):
    """Three-wave coupling at the K point, kappa = kc/sqrt3."""
    kap = KC / np.sqrt(3)
    return R / RHO * (1.5 * kap**2 * L(kap, eps)
                      + beta_val * A_m(eps) * (2 * np.sqrt(3) - 1.5) * kap**3)


def dirac_levels_prediction(R, eps, beta_val, Theta):
    """omega_n^2 = omega0^2(kappa) - 2 t cos((Theta + 2 pi n)/3), sorted."""
    kap = KC / np.sqrt(3)
    d = kap * L(kap, eps) / RHO
    t = t_K_prediction(R, eps, beta_val)
    return np.sort([d - 2 * t * np.cos((Theta + 2 * np.pi * m) / 3) for m in range(3)])
