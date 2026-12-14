"""mu_r -> inf limit against the conducting-liquid (Tonks-Frenkel) literature.

The cubic magnetic energy U3 = (A_m/2) <zeta [ |grad zeta|^2 - (|D| zeta)^2 ]> is evaluated on
a hexagonal triad by FFT and compared with
  - Zubarev & Zubareva, Tech. Phys. 46, 806 (2001) [arXiv:physics/0408112]: for
    eta = sum_j A_j exp(i k_j r) + c.c. the amplitude Hamiltonian (per unit density) has
    the cubic term -3 g k0 (A1 A2 A3 + c.c.) at the critical field (their Eq. 35);
    their H3 = (E^2/8 pi rho) int eta[(grad eta)^2 - (k eta)^2] is U3/rho with A_m = E^2/4pi;
  - Friedrichs & Engel, PRE 64, 021406 (2001): for zeta = sum A_n cos(k_n r) the triad
    term is -gamma A1 A2 A3 with gamma = (3/4) eta k^2, eta = chi/(2 + chi) = beta;
  - the vertex S of this package: U3 = 3 A_m S(k1, k2, k3) (A1 A2 A3 + c.c.).
Finite mu multiplies all of this by beta = (mu - 1)/(mu + 1), as in Zubarev & Zubareva's
dielectric case, where p = (eps - 1)/(eps + 1) multiplies the nonlinear terms.
"""
import numpy as np
import pytest

from rosensweig_ld.model import A_m, S_vertex, RHO, G, KC

S3 = np.sqrt(3.0)


def _triad_cubic_energy(amps, eps=0.0, N=32):
    """<(A_m/2) zeta [|grad zeta|^2 - (|D| zeta)^2]> per area on the primitive hex cell."""
    b1 = KC * np.array([1.0, 0.0])
    b2 = KC * np.array([-0.5, S3 / 2])
    n = np.fft.fftfreq(N, 1.0 / N)
    n1, n2 = np.meshgrid(n, n, indexing="ij")
    Gx, Gy = n1 * b1[0] + n2 * b2[0], n1 * b1[1] + n2 * b2[1]
    K = np.hypot(Gx, Gy)
    s = np.arange(N) / N
    S1, S2 = np.meshgrid(s, s, indexing="ij")
    ph = [2 * np.pi * S1, 2 * np.pi * S2, -2 * np.pi * (S1 + S2)]       # k1 = b1, k2 = b2, k3 = -(b1 + b2)
    zeta = sum(2 * np.real(a * np.exp(1j * p)) for a, p in zip(amps, ph))
    zh = np.fft.fft2(zeta)
    gx = np.real(np.fft.ifft2(1j * Gx * zh))
    gy = np.real(np.fft.ifft2(1j * Gy * zh))
    dz = np.real(np.fft.ifft2(K * zh))
    return 0.5 * A_m(eps) * np.mean(zeta * (gx**2 + gy**2 - dz**2))


@pytest.mark.parametrize("seed", [0, 1, 2])
def test_conductor_triad_coefficient(seed):
    rng = np.random.default_rng(seed)
    amps = (rng.normal(size=3) + 1j * rng.normal(size=3)) * 0.01
    U3 = _triad_cubic_energy(amps)
    triad = 2 * np.real(amps[0] * amps[1] * amps[2])                    # A1 A2 A3 + c.c.
    assert U3 / RHO == pytest.approx(-3 * G * KC * triad, rel=1e-10)    # Zubarev & Zubareva, Eq. 35
    k1, k2 = KC * np.array([1.0, 0.0]), KC * np.array([-0.5, S3 / 2])
    assert U3 == pytest.approx(3 * A_m(0.0) * S_vertex(k1, k2, -(k1 + k2)) * triad, rel=1e-10)


def test_friedrichs_engel_normalisation():
    R = 0.01                                     # A_n cos = 2 R cos: A_FE = 2R, Theta = 0
    U3 = _triad_cubic_energy([R, R, R])
    A_FE = 2 * R
    gamma_FE = -U3 / A_FE**3 / (RHO * G / KC)    # energy unit sigma = rho g / k_c^2, lengths 1/k_c
    assert gamma_FE == pytest.approx(0.75, rel=1e-10)                  # (3/4) eta at eta = 1
