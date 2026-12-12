"""Normal magnetic traction on a periodic interface (fluid mu_r below, vacuum above).

traction_collocation solves the exact transmission problem by Rayleigh collocation
(valid for small slopes). traction_second_order is the analytic expansion
    f = f0 + A_m G0 zeta + (beta A_m / 2) [(G0 zeta)^2 - |grad zeta|^2 - 2 G1[zeta] zeta],
the finite-mu result: the mu -> inf vertex scaled by beta = (mu-1)/(mu+1).
Units: mu_0 = 1, H_inside = 1; period 2 pi (fundamental wavenumber 1).
"""

import numpy as np


def traction_collocation(zeta_f, dzeta_f, mu, N=24, M=256):
    Hi = 1.0
    Ho = mu * Hi
    x = np.linspace(0, 2 * np.pi, M, endpoint=False)
    z = zeta_f(x)
    zp = dzeta_f(x)
    ns = np.arange(-N, N + 1)
    k = np.abs(ns)
    E = np.exp(1j * np.outer(x, ns))
    Pi = E * np.exp(np.outer(z, k))   # decays downward
    Po = E * np.exp(-np.outer(z, k))  # decays upward
    Pi_x, Pi_z = 1j * ns * Pi, k * Pi
    Po_x, Po_z = 1j * ns * Po, -k * Po
    Ni = -zp[:, None] * Pi_x + Pi_z
    No = -zp[:, None] * Po_x + Po_z
    keep = ns != 0  # gauge: no constant in the outer potential
    A1 = np.hstack([Pi, -Po[:, keep]])
    b1 = (Hi - Ho) * z            # phi_i - phi_o = (H_i - H_o) zeta
    A2 = np.hstack([mu * Ni, -No[:, keep]])
    b2 = np.zeros(M)              # mu dN phi_i = dN phi_o
    A = np.vstack([A1, A2])
    b = np.concatenate([b1, b2]).astype(complex)
    c = np.linalg.lstsq(A, b, rcond=None)[0][: 2 * N + 1]
    Hx = -(Pi_x @ c).real
    Hz = Hi - (Pi_z @ c).real
    s = np.sqrt(1 + zp**2)
    Hn = (-zp * Hx + Hz) / s
    Ht = (Hx + zp * Hz) / s
    f = 0.5 * (mu - 1) * (mu * Hn**2 + Ht**2)
    return x, f


def traction_second_order(zhat, mu, x):
    """zhat: dict {integer k: complex coefficient}, zeta = sum_k zhat_k e^{ikx}."""
    Hi = 1.0
    Am = mu * (mu - 1) ** 2 * Hi**2 / (mu + 1)
    beta = (mu - 1) / (mu + 1)

    def field(coef):
        return sum(v * np.exp(1j * kk * x) for kk, v in coef.items()).real

    G0z = {kk: abs(kk) * v for kk, v in zhat.items()}
    dz = {kk: 1j * kk * v for kk, v in zhat.items()}
    G1 = {}
    for k1, v1 in zhat.items():
        for k2, v2 in zhat.items():
            kk = k1 + k2
            G1[kk] = G1.get(kk, 0) + (kk * k2 - abs(kk) * abs(k2)) * v1 * v2
    f0 = 0.5 * (mu - 1) * mu * Hi**2
    lin = Am * field(G0z)
    quad = 0.5 * Am * beta * (field(G0z) ** 2 - field(dz) ** 2 - 2 * field(G1))
    return f0 + lin, f0 + lin + quad
