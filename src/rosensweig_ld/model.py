"""Flat-surface operator and the cubic magnetic vertex (deep layer, linear magnetization)."""

import numpy as np

RHO = G = SIGMA = 1.0
KC = np.sqrt(RHO * G / SIGMA)


def A_m(eps):
    """Coefficient of the magnetic |k| term; eps = 0 is the critical field."""
    return 2.0 * np.sqrt(RHO * G * SIGMA) * (1.0 + eps)


def L(k, eps):
    """Static stiffness of the flat surface: rho*g + sigma*k^2 - A_m*|k|."""
    k = np.abs(k)
    return RHO * G + SIGMA * k**2 - A_m(eps) * k


def beta(mu):
    """Magnetic Atwood number (mu_r - 1)/(mu_r + 1); mu = inf gives 1."""
    if np.isinf(mu):
        return 1.0
    return (mu - 1.0) / (mu + 1.0)


def S_vertex(k1, k2, k3):
    """Symmetrized cubic vertex of the mu -> inf magnetic energy (k1 + k2 + k3 = 0).

    S = -(1/3) * sum_{i<j} (k_i . k_j + |k_i||k_j|).
    The finite-mu vertex is beta(mu) * S. Accepts scalars (1D) or 2-vectors.
    """
    ks = [np.atleast_1d(np.asarray(k, dtype=float)) for k in (k1, k2, k3)]
    s = 0.0
    for i in range(3):
        for j in range(i + 1, 3):
            s += ks[i] @ ks[j] + np.linalg.norm(ks[i]) * np.linalg.norm(ks[j])
    return -s / 3.0
