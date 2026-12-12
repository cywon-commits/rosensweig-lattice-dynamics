"""Hexagonal crystal, K point: C3v-protected Dirac doublet at Theta = 0, and a gap
2 sqrt3 t sin(Theta/3) opened by the triad phase Theta (O(R) model)."""

import numpy as np
import pytest

from rosensweig_ld import bloch_matrix_hex, dirac_levels_prediction, t_K_prediction, beta, L
from rosensweig_ld.model import KC, RHO

K = KC / np.sqrt(3) * np.array([np.cos(np.pi / 6), np.sin(np.pi / 6)])


def k_triplet(R, eps, b, Theta):
    w2 = np.linalg.eigvals(bloch_matrix_hex(K, R, eps, b, theta=(Theta, 0.0, 0.0))).real
    kap = KC / np.sqrt(3)
    d = kap * L(kap, eps) / RHO
    return np.sort(sorted(w2, key=lambda v: abs(v - d))[:3])


@pytest.mark.parametrize("mu", [2.0, 10.0])
def test_dirac_degeneracy_at_zero_theta(mu):
    trip = k_triplet(2e-3, 0.0, beta(mu), 0.0)
    assert abs(trip[2] - trip[1]) < 1e-10
    assert trip[1] - trip[0] > 0  # singlet below the doublet (t > 0)


def test_dirac_gap_converges_to_prediction():
    b, Th = beta(2.0), np.pi / 6
    ratios = []
    for R in (2e-3, 1e-3, 5e-4):
        trip = k_triplet(R, 0.0, b, Th)
        pred = 2 * np.sqrt(3) * t_K_prediction(R, 0.0, b) * np.sin(Th / 3)
        ratios.append((trip[2] - trip[1]) / pred)
    # deviation is O(R): halves with R and tends to 1
    assert abs(ratios[-1] - 1) < 0.02
    assert abs(ratios[-1] - 1) < 0.6 * abs(ratios[0] - 1)


def test_levels_match_prediction_small_R():
    R, b, Th = 5e-4, beta(2.0), np.pi / 2
    trip = k_triplet(R, 0.0, b, Th)
    pred = dirac_levels_prediction(R, 0.0, b, Th)
    t = t_K_prediction(R, 0.0, b)
    assert np.max(abs(np.diff(trip) - np.diff(pred))) < 0.05 * t
