"""Toy model, stage 3 items 1-2: (I-1)-(I-3) and the overdamped phase-diffusion limit.

For gam = 0.1, g4 = 1 and eps in EPS, the hexagon is solved at the stress-free
lattice wavenumber kp*, then the two acoustic Bloch modes are computed along
Gamma-M and Gamma-K.  Outputs (CSV, ratios to the leading-order predictions):

  toy_inviscid.csv      c_T^2 / (kp/4), c_L^2 / (3 kp/4), mu, lambda, mass
  toy_relaxational.csv  D_perp / (Gamma(kp) L''/8), D_par / D_perp, friction
  toy_gamma_modes.csv   lowest Hessian eigenvalues at q = 0 (E2 softening)
  toy_fixed_kc.csv      the pre-stressed lattice kp = 1 at eps = 0.02

Predictions (units rho = g = sigma = 1, L'' = 2):
  mu = lambda = (3/4) kp^2 R^2,  m = 3 kp R^2,  c_T^2 = kp/4,  c_L^2 = 3 c_T^2,
  D_perp = Gamma(kp)/4,  D_par = 3 D_perp,  friction = 3 kp^2 R^2 / Gamma(kp).

usage: python scripts/toy_phonons.py [OUTDIR]     (default data/toy_model)
"""
import csv
import os
import subprocess
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from rosensweig_ld import toy_hex as T  # noqa: E402

GAM, G4 = 0.1, 1.0
EPS = (0.005, 0.01, 0.02, 0.04)
QS = (0.005, 0.01, 0.02, 0.04)
DIRS = {"Gamma-M": (1.0, 0.0), "Gamma-K": (0.0, 1.0)}
MOBILITIES = {"modelA": lambda k: np.ones_like(k),
              "stokes_eta1": lambda k: 1.0 / (2.0 * k)}


def commit():
    try:
        return subprocess.check_output(["git", "rev-parse", "--short", "HEAD"],
                                       cwd=os.path.dirname(__file__), text=True).strip()
    except Exception:
        return "unknown"


def write(path, header, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        w.writerows(rows)


def gamma_modes(st, M=8, n=7):
    H, kk, *_ = T.bloch_blocks(st, (0.0, 0.0), M)
    keep = kk > 1e-12
    return np.linalg.eigvalsh(H[np.ix_(keep, keep)])[:n]


def main(out):
    os.makedirs(out, exist_ok=True)
    tag = commit()
    inv, rel, gm = [], [], []
    for eps in EPS:
        kp = T.stress_free_kp(eps, GAM, G4)
        st = T.solve_static(kp, eps, GAM, G4)
        R = st["R"]
        gm.append([eps, kp, R] + list(gamma_modes(st)))
        for dname, d in DIRS.items():
            e = np.array(d)
            for q in QS:
                m = T.inviscid_phonons(st, q * e)
                Tm, Lm = m["T"], m["L"]
                mu = Tm["stiffness"] / q**2
                l2m = Lm["stiffness"] / q**2
                pmu, pm = 0.75 * kp**2 * R**2, 3 * kp * R**2
                inv.append([eps, kp, R, dname, q, Tm["w2"] / q**2 / (kp / 4),
                            Lm["w2"] / q**2 / (3 * kp / 4), mu / pmu, (l2m - 2 * mu) / pmu,
                            Tm["mass"] / pm, Lm["mass"] / pm, Tm["phase_weight"]])
                if eps == 0.04:
                    continue
                for mname, mob in MOBILITIES.items():
                    G = mob(np.array([kp]))[0]
                    r = T.relaxational_phonons(st, q * e, mob)
                    rel.append([eps, kp, R, mname, dname, q,
                                r["T"]["rate"] / q**2 / (G / 4), r["L"]["rate"] / r["T"]["rate"],
                                r["T"]["friction"] / (3 * kp**2 * R**2 / G)])
        print(f"eps={eps}: kp*={kp:.5f} R={R:.4f} static residual {st['res']:.1e}", flush=True)
    st = T.solve_static(1.0, 0.02, GAM, G4)
    fk = []
    for dname, d in DIRS.items():
        for q in QS:
            m = T.inviscid_phonons(st, q * np.array(d))
            Tm, Lm = m["T"], m["L"]
            pmu = 0.75 * st["R"] ** 2
            mu, l2m = Tm["stiffness"] / q**2, Lm["stiffness"] / q**2
            fk.append([dname, q, st["R"], Tm["w2"] / q**2 / 0.25, Lm["w2"] / q**2 / 0.75,
                       mu / pmu, (l2m - 2 * mu) / pmu, Tm["mass"] / (3 * st["R"] ** 2)])
    meta = f"# gam={GAM} g4={G4} N=36 M=8 commit={tag}"
    write(os.path.join(out, "toy_inviscid.csv"),
          ["eps", "kp", "R", "dir", "q", "cT2_ratio", "cL2_ratio", "mu_ratio", "lambda_ratio",
           "massT_ratio", "massL_ratio", "phase_weight_T"], inv)
    write(os.path.join(out, "toy_relaxational.csv"),
          ["eps", "kp", "R", "mobility", "dir", "q", "Dperp_ratio", "Dpar_over_Dperp",
           "friction_ratio"], rel)
    write(os.path.join(out, "toy_gamma_modes.csv"),
          ["eps", "kp", "R"] + [f"ev{i}" for i in range(7)], gm)
    write(os.path.join(out, "toy_fixed_kc.csv"),
          ["dir", "q", "R", "cT2_ratio", "cL2_ratio", "mu_ratio", "lambda_ratio", "massT_ratio"], fk)
    with open(os.path.join(out, "toy_phonons_meta.txt"), "w") as fh:
        fh.write(meta + "\n")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(__file__), "..", "data", "toy_model"))
