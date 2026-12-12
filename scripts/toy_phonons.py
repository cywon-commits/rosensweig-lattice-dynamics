"""Toy-model phonons (plan stage 3 item 1): sound speeds along the hexagon branch,
on the stress-free lattice and on a lattice pinned at kc.

    python scripts/toy_phonons.py            -> data/toy_phonons.npz

Stored: eps, gamma, kp_star, R, c_T, c_L and a linear-stability flag for both lattices
(speeds are NaN where the hexagons are unstable), Gamma-point mode frequencies
(E1, A1, E2, B1) on the stress-free lattice, the parameters and the commit hash.
"""

import subprocess
from pathlib import Path

import numpy as np

from rosensweig_ld.lattice import HexCell
from rosensweig_ld.toy import ToyModel
from rosensweig_ld.static import HexSolver, stress_free_kp
from rosensweig_ld.bloch import acoustic_speeds, gamma_pattern_modes, bloch_eigs

NMAX = 5
QMAG = 1e-3
G4 = 1.0
GAMMAS = [0.05, 0.1, 0.2]
EPS = np.linspace(0.0, 0.03, 13)


def commit():
    try:
        return subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
    except Exception:
        return "unknown"


def speeds_if_stable(st):
    """(c_T, c_L, stable). Unstable states (any omega^2 < 0 at q = 0 or |q| = QMAG, beyond
    round-off) get NaN speeds: the acoustic branches mix with the soft mode there."""
    w0 = bloch_eigs(st, np.zeros(2))
    w1 = bloch_eigs(st, np.array([QMAG, 0.0]))
    tol = 1e-9 * np.abs(w0).max()
    stable = bool(st.converged and w0.min() > -tol and w1.min() > -tol)
    if not stable:
        return np.nan, np.nan, False
    cT, cL = acoustic_speeds(st, QMAG)
    return cT, cL, True


def gamma_modes(st):
    d = {list(irr)[0]: w2[0] for w2, irr in gamma_pattern_modes(st)}
    return [d.get(k, np.nan) for k in ("E1", "A1", "E2", "B1")]


def main():
    rows = []
    for gam in GAMMAS:
        for eps in EPS:
            m = ToyModel(eps, gam, G4)
            kp, st = stress_free_kp(m, nmax=NMAX)
            cT, cL, ok = speeds_if_stable(st)
            st1 = HexSolver(HexCell(NMAX, 1.0), m).solve(R0=st.R)
            cT1, cL1, ok1 = speeds_if_stable(st1)
            rows.append([gam, eps, kp, st.R, cT, cL, ok, st1.R, cT1, cL1, ok1] + gamma_modes(st))
            print(f"gamma {gam:.3f} eps {eps:.4f} kp* {kp:.5f} R {st.R:.4f} "
                  f"cT^2/(kp/4) {cT**2 / (kp / 4):.5f} cL/cT {cL / cT:.5f} | pinned cT^2/(1/4) {cT1**2 / 0.25:.5f}")
    rows = np.array(rows)
    out = Path(__file__).resolve().parents[1] / "data" / "toy_phonons.npz"
    out.parent.mkdir(exist_ok=True)
    np.savez(out, columns=np.array(["gamma", "eps", "kp_star", "R", "cT", "cL", "stable", "R_pinned",
                                    "cT_pinned", "cL_pinned", "stable_pinned", "w2_E1", "w2_A1", "w2_E2", "w2_B1"]),
             table=rows, nmax=NMAX, qmag=QMAG, g4=G4, commit=commit())
    print("wrote", out)


if __name__ == "__main__":
    main()
