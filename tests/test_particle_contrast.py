"""Continuum phonon inertia is phase inertia (~R^2), not the cones' material mass (~R)."""
import numpy as np
import pytest

from rosensweig_ld import toy_hex as T


@pytest.fixture(scope="module")
def hexes():
    out = []
    for eps in (0.005, 0.02):
        kp = T.stress_free_kp(eps, 0.1, 1.0, N=24)
        out.append(T.solve_static(kp, eps, 0.1, 1.0, N=24))
    return out


def test_mass_scales_as_R2_and_fluid_lags(hexes):
    q = 0.005
    for st in hexes:
        kp, R = st["kp"], st["R"]
        m = T.inviscid_phonons(st, (q, 0.0), M=6)["T"]
        assert m["mass"] / (3 * kp * R**2) == pytest.approx(1, abs=2e-3)
        # surface fluid speed / pattern speed = ||delta zeta|| / |u| -> sqrt(3) kp R
        H, kk, gx, gy, zB = T.bloch_blocks(st, (q, 0.0), M=6)
        S = np.sqrt(kk)
        w2, W = np.linalg.eigh(S[:, None] * H * S[None, :])
        ratios = []
        for j in range(4):
            c = S * W[:, j]
            u, wt = T.phase_projection(c, gx, gy, zB)
            if wt > 0.99:
                ratios.append(np.linalg.norm(c) / np.linalg.norm(u))
        assert ratios and all(r == pytest.approx(np.sqrt(3) * kp * R, rel=3e-3) for r in ratios)
    # a particle model with the cones' material mass (~R) would make c^2 ~ R: the ratio
    # of continuum masses between the two amplitudes is R^2, not R
    (s1, s2) = hexes
    m1 = T.inviscid_phonons(s1, (q, 0.0), M=6)["T"]["mass"]
    m2 = T.inviscid_phonons(s2, (q, 0.0), M=6)["T"]["mass"]
    ratio = (m2 / s2["kp"]) / (m1 / s1["kp"])          # m = 3 rho kp R^2
    assert np.log(ratio) / np.log(s2["R"] / s1["R"]) == pytest.approx(2, abs=0.01)
