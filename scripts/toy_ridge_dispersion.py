"""Dispersion of the ridge-crystal phase mode over a range of q (data for the appendix figure).

    python scripts/toy_ridge_dispersion.py  ->  data/toy_ridge/ridge_dispersion.csv

Stress-free ridge state (eps = 0.02, gam = 0, g4 = 1).  Across the ridges (q along x) the phase
mode is acoustic, omega = c q with c^2 = sigma kp / rho; along the ridges (q along y) it is
omega^2 = q^4 / (4 kp).  Columns: direction, q, omega^2, leading-order omega^2, phase weight.
"""
import csv
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from rosensweig_ld import toy_ridge as TR  # noqa: E402

EPS, GAM = 0.02, 0.0


def main():
    kp = TR.stress_free_kp(EPS, GAM)
    st = TR.solve_static(kp, EPS, GAM)
    rows = []
    for q in np.geomspace(2e-3, 0.5, 25):
        m = TR.phase_mode(st, (q, 0.0))
        rows.append(["x", q, m["w2"], kp * q**2, m["phase_weight"]])
        m = TR.phase_mode(st, (0.0, q))
        rows.append(["y", q, m["w2"], q**4 / (4 * kp), m["phase_weight"]])
    out = os.path.join(os.path.dirname(__file__), "..", "data", "toy_ridge", "ridge_dispersion.csv")
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["direction", "q", "w2", "w2_leading", "phase_weight", "kp", "R"])
        w.writerows([r + [kp, st["R"]] for r in rows])
    print(f"kp* {kp:.5f} R {st['R']:.4f}")
    for r in rows[::6] + rows[1::6]:
        print(r[0], f"q {r[1]:.4f} w2/lead {r[2] / r[3]:.4f} weight {r[4]:.3f}")


if __name__ == "__main__":
    main()
