"""Fig. 2: sound speeds of the hexagonal spike crystal against the pattern amplitude.

Points: nonlinear static hexagons (deep layer, linear magnetisation mu_r), three solvers.
  circles    spectral DN solver, stress-free lattice   data/dn_phonons_mu1.3.npz, _mu1.5.npz (series),
                                                       data/dn_phonons_mu2_mapped_n6*.npz (mapped)
             bars: |c(nmax) - c(nmax - 1)|
  squares    real-space cell solver at eps = 0, stress-free lattice, c from elasticity and the
             exact Goldstone mass   data/hex_bands_analysis_chi{0.5,1}_N24.json, data/hex_gamma_chi2.json
             bars (chi = 0.5, 1): difference to the Bloch band slope
  triangles  boundary elements, lattice pinned at k_c (open)   data/bem_speeds_mu3_n16_p1.4.npz
Lines: leading order c_T = 1/2, c_L = sqrt(3)/2 in units (g sigma/rho)^(1/4);
dashed: c_T of a particle picture with the cones' material mass, (1/2) sqrt(3 k_c R/a), a = 1.03.

usage: python figures/fig2_sound_speed.py [OUT.pdf]
"""
import json
import os
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import style  # noqa: E402

DATA = os.path.join(HERE, "..", "data")
A_CONE = 1.03       # <max(zeta_0, 0)>/R of the leading-order hexagon (notes/continuum_vs_particle.md)


def load(data=DATA):
    """rows: dict(mu, eps, R, cT, cL, eT, eL, method)"""
    rows = []
    for f in ("dn_phonons_mu1.3.npz", "dn_phonons_mu1.5.npz", "dn_phonons_mu2_mapped_n6.npz",
              "dn_phonons_mu2_mapped_n6_t0.05_0.1_0.2.npz"):
        d = np.load(os.path.join(data, f), allow_pickle=True)
        col = {str(c): i for i, c in enumerate(d["columns"])}
        for r in d["table"]:
            rows.append(dict(mu=float(r[col["mu"]]), eps=r[col["eps"]], R=r[col["R"]],
                             cT=r[col["cT"]], cL=r[col["cL"]],
                             eT=abs(r[col["cT"]] - r[col["cT_lowres"]]),
                             eL=abs(r[col["cL"]] - r[col["cL_lowres"]]), method="spectral"))
    for chi in (0.5, 1.0):
        a = json.load(open(os.path.join(data, f"hex_bands_analysis_chi{chi:g}_N24.json")))
        b = json.load(open(os.path.join(data, f"hex_bands_chi{chi:g}_N24.json")))
        sT = 0.5 * (a["c_GM"][0] + a["c_GK"][0]); sL = 0.5 * (a["c_GM"][1] + a["c_GK"][1])
        rows.append(dict(mu=1 + chi, eps=0.0, R=b["R1"], cT=a["cT_elastic"], cL=a["cL_elastic"],
                         eT=abs(a["cT_elastic"] - sT), eL=abs(a["cL_elastic"] - sL), method="cell"))
    a = json.load(open(os.path.join(data, "hex_gamma_chi2.json")))
    b = json.load(open(os.path.join(data, "hex_bands_chi2_N30_gc.json")))
    rows.append(dict(mu=3.0, eps=0.0, R=b["R1"], cT=a["cT_elastic"], cL=a["cL_elastic"],
                     eT=0.0, eL=0.0, method="cell"))
    d = np.load(os.path.join(data, "bem_speeds_mu3_n16_p1.4.npz"), allow_pickle=True)
    col = {str(c): i for i, c in enumerate(d["cols"])}
    for r in d["table"]:
        rows.append(dict(mu=3.0, eps=r[col["eps"]], R=r[col["R"]], cT=r[col["cT"]], cL=r[col["cL"]],
                         eT=0.0, eL=0.0, method="bem"))
    return rows


MARK = {"spectral": dict(marker="o", ms=3.6), "cell": dict(marker="s", ms=3.8), "bem": dict(marker="^", ms=4.2)}


def make_figure(data=DATA):
    style.use()
    rows = load(data)
    fig, ax = plt.subplots(figsize=(style.COL1, 2.75))
    Rs = np.geomspace(0.028, 0.45, 100)
    ax.axhline(0.5, color=style.THEORY, lw=1.0, zorder=1)
    ax.axhline(np.sqrt(3) / 2, color=style.THEORY, lw=1.0, zorder=1)
    ax.plot(Rs, 0.5 * np.sqrt(3 * Rs / A_CONE), color=style.GREY, lw=0.9, ls=(0, (4, 2)), zorder=1)
    for r in rows:
        c = style.C_MU[r["mu"]]
        kw = dict(color=c, mec=c, mew=0.8, mfc=("white" if r["method"] == "bem" else c), ls="none",
                  ecolor=c, elinewidth=0.7, capsize=1.2, capthick=0.6, zorder=3, **MARK[r["method"]])
        ax.errorbar(r["R"], r["cT"], yerr=r["eT"] or None, **kw)
        ax.errorbar(r["R"], r["cL"], yerr=r["eL"] or None, **kw)
    ax.set_xscale("log")
    ax.set_xlim(0.028, 0.45)
    ax.set_ylim(0.0, 1.0)
    style.plain_log_ticks(ax.xaxis, [0.03, 0.1, 0.3])
    ax.set_xlabel(r"Pattern amplitude $k_c R$")
    ax.set_ylabel(r"Sound speed $c\,/(g\sigma/\rho)^{1/4}$")
    ax.text(0.031, 0.885, r"$c_L = \sqrt{3}/2$", fontsize=7, va="bottom")
    ax.text(0.031, 0.515, r"$c_T = 1/2$", fontsize=7, va="bottom")
    ax.text(0.034, 0.185, r"particle picture, $c_T \propto R^{1/2}$", fontsize=7, color=style.GREY,
            rotation=15, rotation_mode="anchor", va="bottom")
    h_mu = [Line2D([], [], ls="none", marker="o", ms=3.6, color=style.C_MU[m], label=rf"$\mu_r = {m:g}$")
            for m in (1.3, 1.5, 2.0, 3.0)]
    h_me = [Line2D([], [], ls="none", color="k", mfc="k", label="spectral", **MARK["spectral"]),
            Line2D([], [], ls="none", color="k", mfc="k", label="real-space cell", **MARK["cell"]),
            Line2D([], [], ls="none", color="k", mfc="white", mew=0.8, label="boundary element (pinned)", **MARK["bem"])]
    leg1 = fig.legend(handles=h_mu, loc="outside upper center", ncol=4, columnspacing=1.0, handletextpad=0.1)
    ax.legend(handles=h_me, loc="lower right", handletextpad=0.2, borderaxespad=0.5)
    return fig


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "fig2_sound_speed.pdf")
    make_figure().savefig(out)
