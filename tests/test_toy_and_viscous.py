"""Toy model (I-1)-(I-3), phase-diffusion limit, and the universal viscous crossover."""
import numpy as np
import pytest

from rosensweig_ld import toy_hex as T
from rosensweig_ld import viscous as V


def test_universal_limits():
    Qc, Oc = V.critical_point()
    assert Qc == pytest.approx(0.762504, abs=1e-6)
    assert Oc.imag == pytest.approx(-0.534429, abs=1e-6)
    assert Qc**2 / 4 == pytest.approx(0.1454, abs=1e-4)        # flat-surface y_c
    slow = V.universal_roots(1e-3)
    assert slow[np.argmin(np.abs(slow))].imag == pytest.approx(-0.5e-6, rel=1e-3)   # D = c^2/(2 nu k^2)
    big = V.universal_roots(1e4)
    om = big[big.real > 0][0]
    assert om.imag == pytest.approx(-2 + np.sqrt(2) / 100, abs=2e-3)               # Lamb, slow approach
    for Q in (0.3, 2.0, 20.0):
        for om in V.universal_roots(Q):
            assert abs(om**2 + 4j * om + 4 * (np.sqrt(1 - 1j * om) - 1) - Q**2) < 1e-10


def test_impedance_limits():
    k, w = 1.3, 0.7
    assert V.impedance(k, w, 1e-9) == pytest.approx(-w**2 / k, rel=1e-6)
    nu, w = 2.0, 1e-4           # Stokes: Z = -i w 2 eta k
    assert V.impedance(k, w, nu) == pytest.approx(-1j * w * 2 * nu * k, rel=1e-3)


@pytest.fixture(scope="module")
def hexagon():
    eps = 0.005
    kp = T.stress_free_kp(eps, 0.1, 1.0, N=24)
    return T.solve_static(kp, eps, 0.1, 1.0, N=24)


def test_phonon_speeds_and_mass(hexagon):
    st, kp, R = hexagon, hexagon["kp"], hexagon["R"]
    m = T.inviscid_phonons(st, (0.005, 0.0), M=6)
    q = 0.005
    assert m["T"]["w2"] / q**2 / (kp / 4) == pytest.approx(1, abs=1e-3)              # (I-3)
    assert m["L"]["w2"] / m["T"]["w2"] == pytest.approx(3, abs=3e-3)                  # c_L = sqrt3 c_T
    mu = m["T"]["stiffness"] / q**2
    lam = m["L"]["stiffness"] / q**2 - 2 * mu
    assert mu / (0.75 * kp**2 * R**2) == pytest.approx(1, abs=1e-3)                   # (I-1)
    assert lam / mu == pytest.approx(1, abs=3e-3)                                     # Cauchy
    assert m["T"]["mass"] / (3 * kp * R**2) == pytest.approx(1, abs=1e-3)             # (I-2)


def test_phase_diffusion_modelA(hexagon):
    r = T.relaxational_phonons(hexagon, (0.005, 0.0), lambda k: np.ones_like(k), M=6)
    q = 0.005
    assert r["T"]["rate"] / q**2 == pytest.approx(0.25, abs=1e-3)                      # Echebarria-Perez-Garcia
    assert r["L"]["rate"] / r["T"]["rate"] == pytest.approx(3, abs=3e-3)


def test_viscous_root_matches_universal(hexagon):
    st, kp = hexagon, hexagon["kp"]
    nu, q = 0.01, 0.01
    c = np.sqrt(T.inviscid_phonons(st, (q, 0.0), M=6)["T"]["w2"]) / q
    a = nu * kp**2
    om_u = [o for o in V.universal_roots(c * q / a) if o.real >= 0][0]
    om, wt, _ = T.viscous_root(st, (q, 0.0), nu, om_u * a, "T", M=6)
    assert abs(om / a - om_u) < 2e-2
