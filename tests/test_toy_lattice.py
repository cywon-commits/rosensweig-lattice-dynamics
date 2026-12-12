"""Spectral hexagonal-cell solver on the conservative toy model (plan stage 3 item 1, and
stage 4 unit tests 1, 5, 6). Covers: flat dispersion, Goldstone pair, Gamma-point C6v
labels, (I-3) sound speeds with Cauchy relation, triad-phase mode frequency, and the
saddle-node with A1 softening (I-7)."""

import numpy as np
import pytest

from rosensweig_ld.lattice import HexCell
from rosensweig_ld.toy import ToyModel
from rosensweig_ld.static import HexSolver, StaticState, refine_fold, stress_free_kp
from rosensweig_ld.bloch import (bloch_eigs, gamma_pattern_modes, acoustic_speeds,
                                  phonon_prediction)


def modes_by_irrep(state):
    return {list(irr)[0]: w2 for w2, irr in gamma_pattern_modes(state)}


@pytest.fixture(scope="module")
def cell():
    return HexCell(nmax=5)


def test_first_star_permutation_rep(cell):
    # six first-star plane waves at Gamma: A1 + B1 + E1 + E2 (B1 = triad phase, sigma_v
    # through G_j); also checks the group action and the character table
    star = np.isclose(cell.Gnorm, cell.kp)
    V = np.zeros((cell.K, star.sum()))
    V[np.where(star)[0], np.arange(star.sum())] = 1.0
    assert cell.decompose(cell.characters(V)) == {"A1": 1, "B1": 1, "E1": 1, "E2": 1}


def test_flat_dispersion(cell):
    # unit test 1: rho omega^2 = k L(k) for zeta0 = 0 (Cowley-Rosensweig)
    m = ToyModel(0.05, 0.1, 1.0)
    flat = StaticState(cell, m, np.zeros(cell.K, complex))
    q = np.array([0.17, 0.08])
    k = np.linalg.norm(cell.G + q, axis=1)
    assert np.allclose(bloch_eigs(flat, q), np.sort(k * m.L(k)), atol=1e-12)


@pytest.mark.parametrize("gamma", [0.2, 0.05])
def test_goldstone_and_gamma_labels(cell, gamma):
    # unit tests 5 and 6
    m = ToyModel(0.0, gamma, 1.0)
    st = HexSolver(cell, m).solve()
    assert st.converged
    d = modes_by_irrep(st)
    assert set(d) == {"E1", "A1", "E2", "B1"}
    assert len(d["E1"]) == 2 and len(d["E2"]) == 2
    assert np.max(np.abs(d["E1"])) < 1e-6 * d["A1"][0]
    assert 0 < d["A1"][0] < d["E2"][0] < d["B1"][0]


def test_triad_phase_mode_converges():
    # omega_B^2 = 6 gamma G0 R / rho in the toy (I-6 structure); deviation O(R)
    cell = HexCell(nmax=5)
    dev = []
    for gamma in (0.2, 0.1, 0.05):
        m = ToyModel(0.0, gamma, 1.0)
        st = HexSolver(cell, m).solve()
        wB = modes_by_irrep(st)["B1"][0]
        dev.append(abs(wB / m.omega2_B_prediction(st.R) - 1))
    assert dev[-1] < 2e-3
    assert dev[2] < 0.6 * dev[1] < 0.6 * 0.6 * dev[0]


@pytest.mark.parametrize("eps", [0.0, 0.005, 0.01])
def test_sound_speeds_stress_free(eps):
    # (I-3) on the stress-free lattice: c_T^2 = L'' G0(kp) / (8 rho), c_L = sqrt3 c_T,
    # isotropic (C6v), independent of eps and gamma once q is measured in units of kp
    m = ToyModel(eps, 0.1, 1.0)
    kp, st = stress_free_kp(m, nmax=5)
    assert kp == pytest.approx(1 + eps, abs=1e-3)
    cT0, cL0 = phonon_prediction(m, kp)
    for ang in (0.0, np.pi / 12, np.pi / 6):
        cT, cL = acoustic_speeds(st, 1e-3, ang)
        assert cT / cT0 == pytest.approx(1, abs=2e-3)
        assert cL / cT == pytest.approx(np.sqrt(3), abs=2e-3)


def test_prestress_breaks_field_independence():
    # with the lattice pinned at kc instead of the stress-free kp, L'(kc) = -2 eps couples
    # strain to amplitude and the shear wave softens far beyond O(eps)
    m = ToyModel(0.01, 0.1, 1.0)
    st = HexSolver(HexCell(nmax=5, kp=1.0), m).solve()
    cT, cL = acoustic_speeds(st, 1e-3)
    assert cT**2 / 0.25 < 0.95
    assert cL / cT > 1.75


def test_saddle_node_and_A1_softening(cell):
    # (I-7): the subcritical branch folds at eps_sn ~ -gamma^2/(30 g4) and the breathing
    # mode softens as omega_A1^2 ~ (eps - eps_sn)^(1/2)
    m = ToyModel(0.0, 0.1, 1.0)
    sol = HexSolver(cell, m)
    br, folds = sol.continuation(sol.solve(), ds=1e-4, steps=80, direction=-1)
    assert len(folds) == 1
    esn, Rsn = refine_fold(br, folds[0])
    assert esn == pytest.approx(m.eps_saddle_node_guess(), rel=0.03)
    pts = []
    for s in br:
        if s.R > Rsn and 1e-7 < s.eps - esn < 2e-5:
            pts.append((s.eps - esn, modes_by_irrep(s)["A1"][0]))
    pts = np.array(pts)
    slope = np.polyfit(np.log(pts[:, 0]), np.log(pts[:, 1]), 1)[0]
    assert slope == pytest.approx(0.5, abs=0.08)
    # beyond the fold (lower branch) the breathing mode is unstable
    lower = [s for s in br[folds[0] + 3:] if s.R > 0]
    assert all(modes_by_irrep(s)["A1"][0] < 0 for s in lower)


def test_line_integral_energy(cell):
    # base.Model.energy (used for models without a closed-form energy, e.g. DN)
    from rosensweig_ld.base import Model
    m = ToyModel(0.01, 0.1, 1.0)
    st = HexSolver(cell, m).solve()
    assert Model.energy(m, cell, st.c) == pytest.approx(m.energy(cell, st.c), rel=1e-12)
