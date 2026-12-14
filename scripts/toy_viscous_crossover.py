"""Toy model, (I-5): propagating-to-diffusive crossover of the phonons.

The full viscous Bloch problem [U'' + Z(|q+G|, w)] c = 0 (flat deep-layer impedance
on every plane wave) is solved for the transverse and longitudinal phase modes along
Gamma-M, for two kinematic viscosities.  Each root is compared with the universal
equation of rosensweig_ld.viscous, Omega(Q) with Omega = w/(nu kp^2) and
Q = c q/(nu kp^2), where c is the inviscid branch speed of the same Bloch problem.

Output: toy_viscous.csv (one row per root).

usage: python scripts/toy_viscous_crossover.py [OUTDIR]   (default data/toy_model)
"""
import csv
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from rosensweig_ld import toy_hex as T  # noqa: E402
from rosensweig_ld import viscous as V  # noqa: E402

EPS, GAM, G4 = 0.005, 0.1, 1.0
NUS = (0.005, 0.01)
QOVER = np.geomspace(0.08, 8.0, 15)          # target Q values (per branch)


def main(out):
    os.makedirs(out, exist_ok=True)
    kp = T.stress_free_kp(EPS, GAM, G4)
    st = T.solve_static(kp, EPS, GAM, G4)
    e = np.array([1.0, 0.0])
    rows = []
    step = QOVER[1] / QOVER[0]
    for i, nu in enumerate(NUS):
        a = nu * kp**2
        for j, (pol, c0) in enumerate((("T", np.sqrt(kp / 4)), ("L", np.sqrt(3 * kp / 4)))):
            for Qt in QOVER * step ** ((2 * i + j) / 4):   # interleaved, so points do not coincide
                q = Qt * a / c0
                if q > 0.08:
                    continue
                c = np.sqrt(T.inviscid_phonons(st, q * e)[pol]["w2"]) / q
                Q = c * q / a
                for om_a in V.universal_roots(Q):
                    if om_a.real < -1e-9:           # one of the +/- pair is enough
                        continue
                    om, wt, it = T.viscous_root(st, q * e, nu, om_a * a, pol)
                    Om = om / a
                    rows.append([nu, pol, q, c, Q, om_a.real, om_a.imag, Om.real, Om.imag,
                                 abs(Om - om_a), wt, it])
            print(f"nu={nu} {pol}: done", flush=True)
    with open(os.path.join(out, "toy_viscous.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["nu", "pol", "q", "c_inviscid", "Q", "Re_Omega_univ", "Im_Omega_univ",
                    "Re_Omega_bloch", "Im_Omega_bloch", "abs_diff", "phase_weight", "newton_its"])
        w.writerows(rows)
    with open(os.path.join(out, "toy_viscous_meta.txt"), "w") as fh:
        fh.write(f"eps={EPS} gam={GAM} g4={G4} kp*={kp:.6f} R={st['R']:.5f} N=36 M=8\n")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(__file__), "..", "data", "toy_model"))
