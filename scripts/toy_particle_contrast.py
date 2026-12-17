"""Continuum crystal versus 'cone = particle with pair potential' (plan stage 3, item 4).

Both pictures give the same static elasticity (central forces on a triangular lattice:
lambda = mu), so they differ only in inertia.  For the hexagon of the toy model at the
stress-free kp*, this script reports from the acoustic Bloch eigenvectors

  m_ratio      phase (continuum) mass / (3 rho kp R^2)                      -> 1
  a            material mass per area of the cones / (rho R): <max(zeta_0, 0)>/R  (O(1))
  cpart2_ratio c^2 of a particle model with the same mu and the material mass,
               divided by the continuum c^2  (prediction 3 kp R / a)
  vfluid_ratio rms horizontal fluid speed at the surface / pattern speed |du/dt|
               (prediction sqrt(3) kp R; a particle model has 1)

usage: python scripts/toy_particle_contrast.py [OUTDIR]   (default data/toy_model)
"""
import csv
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from rosensweig_ld import toy_hex as T  # noqa: E402

GAM, G4 = 0.1, 1.0
EPS = (0.005, 0.01, 0.02, 0.03)
Q = 0.005


def surface_speed_ratio(st, q, pol):
    """rms horizontal surface fluid speed / pattern speed, for the acoustic mode pol."""
    q = np.asarray(q, float)
    H, kk, gx, gy, zB = T.bloch_blocks(st, q)
    S = np.sqrt(kk)
    w2, W = np.linalg.eigh(S[:, None] * H * S[None, :])
    e = q / np.linalg.norm(q)
    t = np.array([-e[1], e[0]])
    best = None
    for j in range(6):
        c = S * W[:, j]
        u, wt = T.phase_projection(c, gx, gy, zB)
        isL = abs(e @ u) > abs(t @ u)
        if (pol == "L") == isL and (best is None or wt > best[0]):
            # psi_G = -i w c_G/|k| and v_h = i k psi: <|v_h|^2> = w^2 sum |c_G|^2
            best = (wt, np.sqrt(np.sum(np.abs(c) ** 2)) / np.sqrt(np.sum(np.abs(u) ** 2)))
    return best[1]


def main(out):
    os.makedirs(out, exist_ok=True)
    rows = []
    for eps in EPS:
        kp = T.stress_free_kp(eps, GAM, G4)
        st = T.solve_static(kp, eps, GAM, G4)
        R = st["R"]
        a = np.mean(np.maximum(st["z"], 0.0)) / R
        for pol in ("T", "L"):
            m = T.inviscid_phonons(st, (Q, 0.0))[pol]
            m_cont = m["mass"]
            c2_cont = m["w2"] / Q**2
            c2_part = c2_cont * m_cont / (a * R)          # same stiffness, material mass rho a R
            rows.append([eps, kp, R, pol, m_cont / (3 * kp * R**2), a, c2_part / c2_cont,
                         3 * kp * R / a, surface_speed_ratio(st, (Q, 0.0), pol), np.sqrt(3) * kp * R])
        print(f"eps={eps}: kp*={kp:.5f} R={R:.4f} a={a:.4f}", flush=True)
    with open(os.path.join(out, "particle_contrast.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["eps", "kp", "R", "pol", "m_ratio", "a", "cpart2_ratio", "cpart2_pred",
                    "vfluid_ratio", "vfluid_pred"])
        w.writerows(rows)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(__file__), "..", "data", "toy_model"))
