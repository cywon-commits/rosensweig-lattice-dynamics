"""Ridge crystal of the toy model (plan stage 3, item 3): smectic phase dynamics.

Checks, at the stress-free kp* (gam = 0 and 0.1, g4 = 1):
  along x  (across ridges): c^2 = sigma kp / rho, B = 2 kp^2 R^2, m = 2 kp R^2;
  along y  (along ridges):  omega^2 = qy^4 / (4 kp)   (no qy^2 term: rotation invariance);
  away from kp*:            omega_y^2/qy^2 -> T/m with T = k f'(k)  (zigzag if f' < 0);
  relaxational Gamma = 1:   rate = qx^2 + qy^4/(4 kp^2)   (Newell-Whitehead-Segel operator).
Outputs CSV in OUTDIR (default data/toy_ridge).

usage: python scripts/toy_ridge_phonons.py [OUTDIR]
"""
import csv
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from rosensweig_ld import toy_ridge as TR  # noqa: E402

CASES = ((0.01, 0.0), (0.02, 0.0), (0.04, 0.0), (0.02, 0.1))


def relax_rate(st, q, M=10):
    H, kk, gx, zB = TR.bloch(st, q, M)
    s, W = np.linalg.eigh(H)                       # Gamma = 1
    d = 1j * gx * zB
    wts = [abs(np.vdot(d, W[:, j])) ** 2 / np.vdot(d, d).real for j in range(4)]
    return s[int(np.argmax(wts))]


def write(path, header, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        w.writerows(rows)


def main(out):
    os.makedirs(out, exist_ok=True)
    xr, yr, rr = [], [], []
    for eps, gam in CASES:
        kp = TR.stress_free_kp(eps, gam)
        st = TR.solve_static(kp, eps, gam)
        R = st["R"]
        for q in (0.002, 0.005, 0.01):
            m = TR.phase_mode(st, (q, 0.0))
            xr.append([eps, gam, kp, R, q, m["w2"] / q**2 / kp, m["stiffness"] / q**2 / (2 * kp**2 * R**2),
                       m["mass"] / (2 * kp * R**2), m["phase_weight"]])
            rr.append([eps, gam, kp, R, "x", q, relax_rate(st, (q, 0.0)) / q**2])
        for q in (0.02, 0.04, 0.08):
            m = TR.phase_mode(st, (0.0, q))
            yr.append([eps, gam, kp, R, q, m["w2"] / (q**4 / (4 * kp)), m["phase_weight"]])
            rr.append([eps, gam, kp, R, "y", q, relax_rate(st, (0.0, q)) / (q**4 / (4 * kp**2))])
        print(f"eps={eps} gam={gam}: kp*={kp:.5f} R={R:.4f} residual {st['res']:.1e}", flush=True)
    # tension away from the stress-free wavenumber (eps = 0.02, gam = 0)
    eps, gam = 0.02, 0.0
    kp = TR.stress_free_kp(eps, gam)
    tr = []
    for dk in (-0.02, -0.01, 0.0, 0.01, 0.02):
        k = kp + dk
        s = TR.solve_static(k, eps, gam)
        h = 1e-4
        fp = (TR.free_energy(k + h, eps, gam) - TR.free_energy(k - h, eps, gam)) / (2 * h)
        qs = np.array([0.01, 0.02])
        w2 = np.array([TR.phase_mode(s, (0.0, q))["w2"] for q in qs])
        intercept = np.polyfit(qs**2, w2 / qs**2, 1)[1]
        mass = TR.phase_mode(s, (0.0, 0.01))["mass"]
        tr.append([dk, k, intercept, k * fp / mass, (2 * k - 2 * (1 + eps)) / 2])
    write(os.path.join(out, "ridge_x.csv"),
          ["eps", "gam", "kp", "R", "qx", "c2_over_kp", "B_ratio", "m_ratio", "phase_weight"], xr)
    write(os.path.join(out, "ridge_y.csv"),
          ["eps", "gam", "kp", "R", "qy", "w2_over_qy4_4kp", "phase_weight"], yr)
    write(os.path.join(out, "ridge_relaxational.csv"),
          ["eps", "gam", "kp", "R", "dir", "q", "rate_ratio"], rr)
    write(os.path.join(out, "ridge_tension.csv"),
          ["k_minus_kpstar", "k", "intercept_w2_over_qy2", "k_fprime_over_m", "half_Lprime"], tr)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(__file__), "..", "data", "toy_ridge"))
