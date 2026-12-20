"""Fig. 6 (appendix): strain-amplitude coupling in the conserved toy model.

Points: Bloch eigenvalues omega^2/q^2 (q = 2e-3) of the acoustic phonons of hexagons on a lattice
pinned at k_p = 1.01 and 1.02 (gamma = 0.1, g4 = 1), against the distance of the field from the
saddle node (data/toy_model/fold_softening.csv, scripts/toy_fold_softening.py on the branch
fold-softening).  Lines: one-mode formula, no adjusted parameter,
    c_T^2 = L'' k/8 + 3L'/8 - L'^2 k/(2 kap_E),   c_L^2 = 3L'' k/8 + L'/8 - L'^2 k/(2 kap_E) - L'^2 k/kap_A,
    kap_A = 60 g4 R^2 - 4 gamma R,  kap_E = 8 gamma R - 12 g4 R^2,  L(k_p) = 2 gamma R - 15 g4 R^2.

usage: python figures/fig6_fold_softening.py [OUT.pdf]
"""
import csv
import os
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import style  # noqa: E402

DATA = os.path.join(HERE, "..", "data")
GAM, G4 = 0.1, 1.0


def one_mode(kp, d):
    L = GAM**2 / (15 * G4) - 2 * kp * d            # L(kp, eps_sn + d)
    R = (2 * GAM + np.sqrt(4 * GAM**2 - 60 * G4 * L)) / (30 * G4)
    L1 = 2 * kp - 2 * ((1 + kp**2 - GAM**2 / (15 * G4)) / (2 * kp) + d)
    kA, kE = 60 * G4 * R**2 - 4 * GAM * R, 8 * GAM * R - 12 * G4 * R**2
    cT2 = kp / 4 + 3 * L1 / 8 - L1**2 * kp / (2 * kE)
    return cT2, 3 * kp / 4 + L1 / 8 - L1**2 * kp / (2 * kE) - L1**2 * kp / kA


def make_figure(data=DATA):
    style.use()
    with open(os.path.join(data, "toy_model", "fold_softening.csv")) as fh:
        rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(fh)]
    fig, ax = plt.subplots(figsize=(style.COL1, 2.75))
    d = np.geomspace(1.2e-5, 5e-3, 300)
    ls = {1.01: "-", 1.02: (0, (4, 1.6))}
    for kp in (1.01, 1.02):
        cT2, cL2 = one_mode(kp, d)
        ax.plot(d, cT2, color=style.DATA, ls=ls[kp], lw=1.0, zorder=2)
        ax.plot(d, cL2, color=style.ACCENT, ls=ls[kp], lw=1.0, zorder=2)
        sel = [r for r in rows if abs(r["kp"] - kp) < 1e-9]
        x = [r["eps_minus_fold"] for r in sel]
        fill = kp == 1.01
        ax.plot(x, [r["cT2"] for r in sel], ls="none", marker="o", ms=3.6, mew=0.7, mec=style.DATA,
                mfc=style.DATA if fill else "white", zorder=3)
        ax.plot(x, [r["cL2"] for r in sel], ls="none", marker="^", ms=3.8, mew=0.7, mec=style.ACCENT,
                mfc=style.ACCENT if fill else "white", zorder=3)
    ax.axhline(0, color="#BBBBBB", lw=0.6, zorder=0)
    ax.set_xscale("log")
    ax.set_xlim(1.2e-5, 5e-3)
    ax.set_ylim(-1.45, 0.95)
    ax.set_xlabel(r"Field above the saddle node, $\epsilon - \epsilon_{\mathrm{sn}}$")
    ax.set_ylabel(r"Squared sound speed $\omega^2/q^2$")
    ax.text(4.3e-3, 0.80, "longitudinal", color=style.ACCENT, fontsize=7, ha="right", va="bottom")
    ax.text(4.3e-3, 0.065, "transverse", color=style.DATA, fontsize=7, ha="right", va="bottom")
    from matplotlib.lines import Line2D
    h = [Line2D([], [], color="k", lw=1.0, ls="-", marker="s", ms=3.4, label=r"$k_p = 1.01$"),
         Line2D([], [], color="k", lw=1.0, ls=ls[1.02], marker="s", ms=3.4, mfc="white", mew=0.7,
                label=r"$k_p = 1.02$")]
    ax.legend(handles=h, loc="lower right", handlelength=2.6, title="points: Bloch; lines: formula",
              title_fontsize=7, alignment="left")
    return fig


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "fig6_fold_softening.pdf")
    make_figure().savefig(out)
