"""Fig. 2: sound speeds of the hexagonal spike crystal (a) against the pattern amplitude and
(b) against the inverse squared frequency of the breathing mode A1 near the saddle node.

Points: nonlinear static hexagons (deep layer, linear magnetisation mu_r), three solvers.
  circles    spectral DN solver, stress-free lattice   data/dn_phonons_mu1.3.npz, _mu1.5.npz (series),
                                                       data/dn_phonons_mu2_mapped_n6*.npz (mapped)
             bars: |c(nmax) - c(nmax - 1)|
  squares    real-space cell solver at eps = 0, stress-free lattice, c from elasticity and the
             exact Goldstone mass   data/hex_bands_analysis_chi{0.5,1}_N24.json, data/hex_gamma_chi2.json
             bars (chi = 0.5, 1): difference to the Bloch band slope
  triangles  boundary elements (BEM), mu_r = 3: open = lattice pinned at k_c (n = 16; thin line joins
             them), filled = stress-free lattice (n = 12)
             data/bem_speeds_mu3_n16_p1.4.npz, data/bem_speed_scan_mu3.csv (scripts/bem_speed_scan.py)
             bars (pinned, three states): |c(n = 16) - c(n = 12)|
  mu_r = 2 near the saddle node (mapped spectral solver, nmax 5, no bars): stress-free lattice
             data/dn_free_speeds_mu2_n5.jsonl (scripts/dn_free_speeds.py), lattice pinned at k_c
             data/dn_pinned_speeds_mu2.jsonl (scripts/dn_pinned_speeds.py); open = pinned
Panel (b): the same mu_r = 2 states, c^2 against 1/omega_A1^2; lines: least-squares straight lines.
Lines: leading order c_T = 1/2, c_L = sqrt(3)/2 in units (g sigma/rho)^(1/4);
dashed: c_T of a particle picture with the cones' material mass, (1/2) sqrt(3 k_c R/a), a = 1.03.

usage: python figures/fig2_sound_speed.py [OUT.pdf]
"""
import csv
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
    bem = {round(float(r[col["eps"]]), 4): dict(mu=3.0, eps=r[col["eps"]], R=r[col["R"]], cT=r[col["cT"]],
                                               cL=r[col["cL"]], eT=0.0, eL=0.0, method="bem")
           for r in d["table"]}
    with open(os.path.join(data, "bem_speed_scan_mu3.csv")) as fh:
        scan = [{k: (v if k == "lattice" else float(v)) for k, v in r.items()} for r in csv.DictReader(fh)]
    coarse = {round(r["eps"], 4): r for r in scan if r["lattice"] == "pinned" and r["n"] == 12}
    for r in scan:
        if r["lattice"] == "pinned" and r["n"] == 16:
            bem[round(r["eps"], 4)] = dict(mu=3.0, eps=r["eps"], R=r["R"], cT=r["cT"], cL=r["cL"],
                                           eT=0.0, eL=0.0, method="bem")
    for k, c in coarse.items():
        if k in bem:
            bem[k]["eT"] = abs(bem[k]["cT"] - c["cT"]); bem[k]["eL"] = abs(bem[k]["cL"] - c["cL"])
    rows += list(bem.values())
    finest = {}
    for r in scan:
        if r["lattice"] == "free" and r["kp_converged"] == 1:
            k = round(r["eps"], 4)
            if k not in finest or r["n"] > finest[k]["n"]:
                finest[k] = r
    for r in finest.values():
        if True:
            rows.append(dict(mu=3.0, eps=r["eps"], R=r["R"], cT=r["cT"], cL=r["cL"], eT=0.0, eL=0.0,
                             method="bem_free"))
    for r in near_fold(data):
        rows.append(dict(mu=2.0, eps=r["eps"], R=r["R"], cT=r["cT"], cL=r["cL"], eT=0.0, eL=0.0,
                         method="spectral_pin" if r["lattice"] == "pinned" else "spectral"))
    return rows


def near_fold(data=DATA):
    """mu_r = 2 states near the saddle node: dict(lattice, eps, R, cT, cL, w2A)"""
    out = []
    for line in open(os.path.join(data, "dn_free_speeds_mu2_n5.jsonl")):
        r = json.loads(line)
        if "cT" in r:
            out.append(dict(lattice="free", eps=r["eps"], R=r["R"], cT=r["cT"], cL=r["cL"], w2A=r["w2_A1"]))
    for line in open(os.path.join(data, "dn_pinned_speeds_mu2.jsonl")):
        r = json.loads(line)
        if r.get("n5"):
            out.append(dict(lattice="pinned", eps=r["eps"], w2A=r["n5"]["w2_A1"],
                            **{k: r["n5"][k] for k in ("R", "cT", "cL")}))
    return out


MARK = {"spectral": dict(marker="o", ms=3.6), "cell": dict(marker="s", ms=3.8), "bem": dict(marker="^", ms=4.2),
        "bem_free": dict(marker="^", ms=4.2), "spectral_pin": dict(marker="o", ms=3.6)}


def make_figure(data=DATA):
    style.use()
    rows = load(data)
    fig, (ax, bx) = plt.subplots(2, 1, figsize=(style.COL1, 4.9), gridspec_kw=dict(height_ratios=[1.45, 1.0]),
                                 layout="constrained")
    Rs = np.geomspace(0.028, 0.45, 100)
    ax.axhline(0.5, color=style.THEORY, lw=1.0, zorder=1)
    ax.axhline(np.sqrt(3) / 2, color=style.THEORY, lw=1.0, zorder=1)
    ax.plot(Rs, 0.5 * np.sqrt(3 * Rs / A_CONE), color=style.GREY, lw=0.9, ls=(0, (4, 2)), zorder=1)
    pin = sorted((r for r in rows if r["method"] == "bem"), key=lambda r: r["R"])
    for key in ("cT", "cL"):
        ax.plot([r["R"] for r in pin], [r[key] for r in pin], color=style.C_MU[3.0], lw=0.6, zorder=2)
    pin2 = sorted((r for r in rows if r["method"] == "spectral_pin"), key=lambda r: r["R"])
    for key in ("cT", "cL"):
        ax.plot([r["R"] for r in pin2], [r[key] for r in pin2], color=style.C_MU[2.0], lw=0.6, zorder=2)
    for r in rows:
        c = style.C_MU[r["mu"]]
        kw = dict(color=c, mec=c, mew=0.8, mfc=("white" if r["method"] in ("bem", "spectral_pin") else c), ls="none",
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
            Line2D([], [], ls="none", color="k", mfc="k", label="collocation", **MARK["cell"]),
            Line2D([], [], ls="none", color="k", mfc="k", label="BEM", **MARK["bem"]),
            Line2D([], [], ls="none", color="k", mfc="white", mew=0.8, label="open: pinned", **MARK["bem"])]
    hs = [h for pair in zip(h_mu, h_me) for h in pair]          # column-major: colour above method
    fig.legend(handles=hs, loc="outside upper center", ncol=4, columnspacing=1.0, handletextpad=0.1)
    style.panel_label(ax, "a")
    style.panel_label(bx, "b")

    # (b) mu_r = 2 near the saddle node: c^2 against 1/omega_A1^2
    c2 = style.C_MU[2.0]
    nf = near_fold(data)
    xs = np.linspace(0, 165, 50)
    for lat, fill in (("pinned", "white"), ("free", c2)):
        sel = [r for r in nf if r["lattice"] == lat]
        x = np.array([1 / r["w2A"] for r in sel])
        for key, mk in (("cL", "o"), ("cT", "o")):
            y = np.array([r[key] ** 2 for r in sel])
            bx.plot(xs, np.polyval(np.polyfit(x, y, 1), xs), color=style.THEORY, lw=0.8, zorder=1)
            bx.plot(x, y, ls="none", marker=mk, ms=3.6, mew=0.8, mec=c2, mfc=fill, zorder=3)
    bx.set_xlim(0, 165)
    bx.set_ylim(0.0, 0.66)
    bx.set_xlabel(r"Inverse squared breathing-mode frequency $1/\omega_{A_1}^2$")
    bx.set_ylabel(r"Squared speed $c^2$")
    bx.text(120, 0.235, r"$c_T^2$, both lattices", fontsize=7, ha="center", va="bottom")
    bx.text(160, 0.545, r"$c_L^2$, stress-free", fontsize=7, ha="right", va="bottom")
    bx.text(100, 0.36, r"$c_L^2$, pinned", fontsize=7, ha="left", va="bottom")
    return fig


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "fig2_sound_speed.pdf")
    make_figure().savefig(out)
