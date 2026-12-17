"""Ridge crystal = 2D smectic: sound across, q^4 undulation along, tension k f'(k)."""
import numpy as np
import pytest

from rosensweig_ld import toy_ridge as TR


@pytest.fixture(scope="module")
def ridge():
    kp = TR.stress_free_kp(0.01, 0.0)
    return TR.solve_static(kp, 0.01, 0.0)


def test_sound_across_ridges(ridge):
    kp, R, q = ridge["kp"], ridge["R"], 0.002
    m = TR.phase_mode(ridge, (q, 0.0))
    assert m["w2"] / q**2 == pytest.approx(kp, rel=5e-4)                   # c^2 = sigma kp / rho
    assert m["stiffness"] / q**2 == pytest.approx(2 * kp**2 * R**2, rel=5e-4)
    assert m["mass"] == pytest.approx(2 * kp * R**2, rel=5e-4)


def test_undulation_along_ridges(ridge):
    kp, q = ridge["kp"], 0.04
    assert TR.phase_mode(ridge, (0.0, q))["w2"] == pytest.approx(q**4 / (4 * kp), rel=1e-4)


def test_tension_is_k_fprime(ridge):
    eps, k = 0.01, ridge["kp"] - 0.01                                       # dilated: zigzag side
    s = TR.solve_static(k, eps, 0.0)
    h = 1e-4
    fp = (TR.free_energy(k + h, eps, 0.0) - TR.free_energy(k - h, eps, 0.0)) / (2 * h)
    qs = np.array([0.01, 0.02])
    w2 = np.array([TR.phase_mode(s, (0.0, q))["w2"] for q in qs])
    a = np.polyfit(qs**2, w2 / qs**2, 1)[1]
    assert a < 0
    assert a == pytest.approx(k * fp / TR.phase_mode(s, (0.0, 0.01))["mass"], rel=2e-3)
