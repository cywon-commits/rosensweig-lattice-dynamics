"""Strain-amplitude coupling near the saddle node (toy model, lattice pinned off k_c + eps).

    python scripts/toy_fold_softening.py  ->  data/toy_model/fold_softening.csv

One-mode ansatz zeta = sum_j 2 (R + r_j) cos[k_j . (x - u)] in
F = 1/2 zeta L zeta - (gam/3) zeta^3 + (g4/4) zeta^4, kinetic energy (rho/2) zeta_t G0^-1 zeta_t.
Under C6v the strain is A1 (dilation) + E2 (shear) and the first-shell amplitudes r_j are
A1 (breathing) + E2, so each strain component couples linearly to one amplitude mode, with
the coupling constant L'(k) (it vanishes on the stress-free lattice of this model).
Eliminating the amplitudes at q -> 0 (rho = 1, G0 = k):

    c_T^2 = L'' k / 8 + 3 L' / 8 - L'^2 k^2 / (4 w_E^2)
    c_L^2 = 3 L'' k / 8 + L' / 8 - L'^2 k^2 / (4 w_E^2) - L'^2 k^2 / (2 w_A^2)

w_A^2 = k kap_A / 2, kap_A = 60 g4 R^2 - 4 gam R  (-> 0 at the saddle node R = gam / 15 g4)
w_E^2 = k kap_E / 2, kap_E = 8 gam R - 12 g4 R^2  (-> 0 at the hexagon-stripe instability)

The script compares these with the Bloch eigenvalues of the full toy model, using
(a) the measured Gamma-point frequencies w_A, w_E and (b) the one-mode kap_A, kap_E.
"""

import csv
from pathlib import Path

import numpy as np

from rosensweig_ld.toy_hex import L_flat, solve_static, bloch_blocks, inviscid_phonons

GAM, G4, QMAG = 0.1, 1.0, 2e-3


def gamma_modes(st, M=8):
    """w^2 of the A1 (breathing) and E2 first-shell amplitude modes at q = 0."""
    H, kk, gx, gy, _ = bloch_blocks(st, np.zeros(2), M)
    S = np.sqrt(kk)
    w2, W = np.linalg.eigh(S[:, None] * H * S[None, :])
    shell = np.isclose(kk, st["kp"])
    phi = np.arctan2(gy[shell], gx[shell])
    basis = {"A1": [np.ones(6)], "E2": [np.cos(2 * phi), np.sin(2 * phi)]}
    out = {}
    for name, vecs in basis.items():
        wt = np.zeros(len(w2))
        for v in vecs:
            c = S[shell, None] * W[shell, :]
            wt += np.abs(v @ c) ** 2 / (v @ v) / np.sum((S[:, None] * W) ** 2, axis=0)
        j = np.argsort(-wt)[: len(vecs)]
        out[name] = (float(np.mean(w2[j])), float(np.min(wt[j])))
    return out


def theory(kp, eps, R, wA2=None, wE2=None):
    L1, L2 = 2 * kp - 2 * (1 + eps), 2.0
    if wA2 is None:
        wA2 = kp * (60 * G4 * R**2 - 4 * GAM * R) / 2
        wE2 = kp * (8 * GAM * R - 12 * G4 * R**2) / 2
    cT2 = L2 * kp / 8 + 3 * L1 / 8 - L1**2 * kp**2 / (4 * wE2)
    cL2 = 3 * L2 * kp / 8 + L1 / 8 - L1**2 * kp**2 / (4 * wE2) - L1**2 * kp**2 / (2 * wA2)
    return cT2, cL2


def main():
    rows = []
    for kp in (1.01, 1.02):
        # fold of the one-mode branch at this lattice: L(kp) = gam^2 / (15 g4)
        e_sn = (1 + kp**2 - GAM**2 / (15 * G4)) / (2 * kp) - 1
        for d in (2e-5, 5e-5, 1e-4, 2e-4, 4e-4, 8e-4, 1.6e-3, 3.2e-3):
            eps = e_sn + d
            st = solve_static(kp, eps, GAM, G4)
            if st["res"] > 1e-10 or st["R"] < 1e-4:
                continue
            g = gamma_modes(st)
            sp = {}
            for ang in (0.0, np.pi / 6):
                q = QMAG * np.array([np.cos(ang), np.sin(ang)])
                ph = inviscid_phonons(st, q)
                sp[ang] = (ph["T"]["w2"] / QMAG**2, ph["L"]["w2"] / QMAG**2)
            cT2, cL2 = sp[0.0]
            tA = theory(kp, eps, st["R"], g["A1"][0], g["E2"][0])
            tB = theory(kp, eps, st["R"])
            rows.append(dict(kp=kp, eps=eps, eps_minus_fold=d, R=st["R"], Lprime=2 * kp - 2 * (1 + eps),
                             wA2=g["A1"][0], wE2=g["E2"][0], wtA=g["A1"][1], wtE=g["E2"][1],
                             cT2=cT2, cL2=cL2, cT2_30deg=sp[np.pi / 6][0], cL2_30deg=sp[np.pi / 6][1],
                             cT2_theory_w=tA[0], cL2_theory_w=tA[1],
                             cT2_theory_onemode=tB[0], cL2_theory_onemode=tB[1]))
            r = rows[-1]
            print(f"kp {kp} eps-e_sn {d:.1e} R {r['R']:.5f} wA2 {r['wA2']:.3e} wE2 {r['wE2']:.3e} | "
                  f"cT2 {cT2:.4f} th {tA[0]:.4f} ({tB[0]:.4f}) | cL2 {cL2:+.4f} th {tA[1]:+.4f} ({tB[1]:+.4f}) | "
                  f"aniso {abs(r['cL2_30deg'] - cL2):.1e}", flush=True)
    out = Path(__file__).resolve().parents[1] / "data" / "toy_model" / "fold_softening.csv"
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print("wrote", out)


if __name__ == "__main__":
    main()
