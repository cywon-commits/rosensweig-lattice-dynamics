"""1D ridges: Bragg gap at q = kc/2 equals g kc^2 R [1/4 - eps + beta (1 + eps)]
to leading order in R (plane-wave expansion of the O(R) model)."""

import numpy as np
import pytest

from rosensweig_ld import bloch_matrix_1d, gap_1d_prediction, beta, L
from rosensweig_ld.model import KC, RHO


@pytest.mark.parametrize("mu", [1.5, 2.0, 10.0, np.inf])
@pytest.mark.parametrize("eps", [0.0, 0.1])
def test_gap_matches_prediction(mu, eps):
    R = 1e-3
    b = beta(mu)
    w2 = np.linalg.eigvals(bloch_matrix_1d(KC / 2, R, eps, b)).real
    w0 = (KC / 2) * L(KC / 2, eps) / RHO
    pair = sorted(w2, key=lambda v: abs(v - w0))[:2]
    gap = abs(pair[0] - pair[1])
    assert gap / gap_1d_prediction(R, eps, b) == pytest.approx(1.0, abs=2e-3)
