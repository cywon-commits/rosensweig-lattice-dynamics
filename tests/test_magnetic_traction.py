"""Finite-mu cubic vertex = beta x (mu -> inf vertex): residual after the
second-order expansion must scale as zeta^3 (halving the amplitude -> 1/8)."""

import numpy as np
import pytest

from rosensweig_ld import traction_collocation, traction_second_order


def residuals(mu, s):
    a, b, ph = 1.0 * s, 0.7 * s, 0.3
    zf = lambda x: a * np.cos(x) + b * np.cos(2 * x + ph)
    dzf = lambda x: -a * np.sin(x) - 2 * b * np.sin(2 * x + ph)
    zhat = {1: a / 2, -1: a / 2, 2: b / 2 * np.exp(1j * ph), -2: b / 2 * np.exp(-1j * ph)}
    x, f = traction_collocation(zf, dzf, mu)
    p1, p2 = traction_second_order(zhat, mu, x)
    return np.max(abs(f - p1)), np.max(abs(f - p2))


@pytest.mark.parametrize("mu", [1.5, 3.0, 20.0])
def test_second_order_residual_is_cubic(mu):
    e1_big, e2_big = residuals(mu, 1e-2)
    e1_small, e2_small = residuals(mu, 5e-3)
    # the second-order term removes most of the error ...
    assert e2_big < 0.1 * e1_big
    # ... and what remains is O(zeta^3)
    assert 1 / 8 * 0.7 < e2_small / e2_big < 1 / 8 * 1.3
