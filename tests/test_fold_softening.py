"""Strain-amplitude coupling: Bloch speeds of the toy model on a pinned lattice against the
one-mode formula with the measured Gamma-point frequencies (scripts/toy_fold_softening.py)."""
import importlib.util
from pathlib import Path

import numpy as np

from rosensweig_ld.toy_hex import solve_static, inviscid_phonons

spec = importlib.util.spec_from_file_location(
    "tfs", Path(__file__).resolve().parents[1] / "scripts" / "toy_fold_softening.py")
tfs = importlib.util.module_from_spec(spec)
spec.loader.exec_module(tfs)


def _case(kp, d):
    e_sn = (1 + kp**2 - tfs.GAM**2 / (15 * tfs.G4)) / (2 * kp) - 1
    st = solve_static(kp, e_sn + d, tfs.GAM, tfs.G4)
    g = tfs.gamma_modes(st)
    ph = inviscid_phonons(st, np.array([tfs.QMAG, 0.0]))
    num = (ph["T"]["w2"] / tfs.QMAG**2, ph["L"]["w2"] / tfs.QMAG**2)
    return num, tfs.theory(kp, e_sn + d, st["R"], g["A1"][0], g["E2"][0]), g


def test_softening_formula():
    num, th, g = _case(1.02, 4e-4)
    assert g["A1"][1] > 0.9 and g["E2"][1] > 0.9          # modes identified
    assert abs(num[0] - th[0]) < 1e-3 and abs(num[1] - th[1]) < 5e-3
    assert num[1] < 0.6 * 0.75                           # longitudinal speed strongly reduced
    assert num[0] > 0.6 * 0.25                           # transverse much less


def test_long_wave_compression_instability_near_fold():
    num, th, _ = _case(1.02, 5e-5)
    assert num[1] < 0 and th[1] < 0 and num[0] > 0
    assert abs(num[1] - th[1]) < 0.03
