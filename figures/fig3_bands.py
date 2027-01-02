"""Fig. 3: Bloch bands of the nonlinear spike crystal (mu_r = 2, critical field, stress-free lattice).

Points: omega = sqrt(eig(G_q K_q)) of the real-space cell solver along Gamma-M-K-Gamma, 15 wave
vectors (data/hex_bands_chi1_N24.json; chi = mu_r - 1 = 1, N = 24).  Thin lines join the sorted
eigenvalues (guide to the eye; they do not follow crossings).
Black lines: leading-order acoustic slopes c_T = sqrt(k*)/2, c_L = sqrt(3 k*)/2 (k* from the same file).
Dotted: long gravity wave of the flat layer at the critical field, omega^2 = q (1 - q)^2.

usage: python figures/fig3_bands.py [OUT.pdf]
"""
import json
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
NB = 7


def make_figure(data=DATA):
    style.use()
    d = json.load(open(os.path.join(data, "hex_bands_chi1_N24.json")))
    s = np.array(d["s"]); w2 = np.array(d["omega2"])[:, :NB]
    w = np.sqrt(np.clip(w2, 0, None))
    ks = d["kstar"]
    ticks = [s[i] for i, l in enumerate(d["labels"]) if l] + [s[-1]]
    fig, ax = plt.subplots(figsize=(style.COL1, 2.9))
    for x in ticks[1:-1]:
        ax.axvline(x, color="#BBBBBB", lw=0.5, zorder=0)
    for j in range(NB):
        ax.plot(s, w[:, j], color=style.DATA, lw=0.5, alpha=0.45, zorder=2)
        ax.plot(s, w[:, j], "o", ms=2.6, color=style.DATA, zorder=3)
    q = np.linspace(0, 0.2, 50)
    cT, cL = np.sqrt(ks) / 2, np.sqrt(3 * ks) / 2
    for c in (cT, cL):
        ax.plot(q, c * q, color=style.THEORY, lw=1.0, zorder=4)
        ax.plot(s[-1] - q, c * q, color=style.THEORY, lw=1.0, zorder=4)
    qg = np.linspace(0, 0.17, 60)
    for x in (qg, s[-1] - qg):
        ax.plot(x, np.sqrt(qg) * (1 - qg), color=style.GREY, lw=0.9, ls=(0, (1, 1.5)), zorder=1)
    ax.set_xlim(s[0], s[-1]); ax.set_ylim(0, 0.72)
    ax.set_xticks(ticks); ax.set_xticklabels([r"$\Gamma$", "M", "K", r"$\Gamma$"])
    ax.tick_params(axis="x", which="both", top=False, length=0)
    ax.set_ylabel(r"Frequency $\omega/\sqrt{g k_c}$")
    for name, lev in (("$A_1$", w[0, 2]), ("$E_2$", w[0, 3]), ("$B_1$", w[0, 5])):
        ax.annotate(name, xy=(s[-1], lev), xytext=(4, 0), textcoords="offset points", fontsize=7,
                    va="center", ha="left", annotation_clip=False)
    ax.text(0.21, 0.088, r"$c_T q$", fontsize=7, ha="left", va="center")
    ax.text(0.21, 0.19, r"$c_L q$", fontsize=7, ha="left", va="center")
    ax.text(0.19, 0.345, "gravity wave", fontsize=7, color=style.GREY, ha="left", va="center")
    return fig


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "fig3_bands.pdf")
    make_figure().savefig(out)
