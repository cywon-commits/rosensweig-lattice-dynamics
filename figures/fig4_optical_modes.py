"""Fig. 4: subcritical hexagon branches and the Gamma-point optical modes A1 and B1.

beta = (mu_r - 1)/(mu_r + 1); eps is the reduced field, A_m = 2 sqrt(rho g sigma)(1 + eps).
(a) Branches k_c R(eps) on the lattice pinned at k_c, in the weakly nonlinear scaling (eps/beta^2,
    k_c R/beta).  Continuation data: data/dn_phonons_mu1.3.npz, _mu1.5.npz,
    _mu2_mapped_n6_t0.05_0.1_0.2.npz (spectral, nmax 4), data/bem_branch_mu3_n16_p1.4.npz (BEM).
    Dashed part: below the saddle node.  Black: amplitude equation for beta -> 0,
    2R = [gamma +- sqrt(gamma^2 + 4 eps G)]/(2G), gamma = 3 beta/4, G = (24 sqrt3 - 25)/16.
(b) omega^2 of the breathing mode A1 on the upper branch against the distance to the saddle node
    (stress-free lattice; spectral solver, tables of the same files and _mu2_mapped_n6.npz).
(c) omega^2 of the triad-phase mode B1 over the leading-order prediction 9 beta (1 + eps) k_c R.
    Circles: spectral; squares: real-space cell solver at eps = 0
    (data/hex_bands_analysis_chi{0.5,1}_N24.json, data/hex_gamma_chi2.json: gamma_dynamic B1).

usage: python figures/fig4_optical_modes.py [OUT.pdf]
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
S3 = np.sqrt(3.0)
BRANCH = {1.3: "dn_phonons_mu1.3.npz", 1.5: "dn_phonons_mu1.5.npz",
          2.0: "dn_phonons_mu2_mapped_n6_t0.05_0.1_0.2.npz", 3.0: "bem_branch_mu3_n16_p1.4.npz"}
TABLES = {1.3: ["dn_phonons_mu1.3.npz"], 1.5: ["dn_phonons_mu1.5.npz"],
          2.0: ["dn_phonons_mu2_mapped_n6.npz", "dn_phonons_mu2_mapped_n6_t0.05_0.1_0.2.npz"]}


def beta(mu):
    return (mu - 1) / (mu + 1)


def load_branch(mu, data):
    d = np.load(os.path.join(data, BRANCH[mu]), allow_pickle=True)
    e, R = (d["eps"], d["R"]) if "eps" in d.files else (d["branch_eps"], d["branch_R"])
    return np.asarray(e), np.asarray(R), float(d["eps_sn"]), float(d["R_sn"])


def load_table(mu, data):
    out = []
    for f in TABLES[mu]:
        d = np.load(os.path.join(data, f), allow_pickle=True)
        col = {str(c): i for i, c in enumerate(d["columns"])}
        for r in d["table"]:
            out.append({k: r[i] for k, i in col.items()})
    return out


def make_figure(data=DATA):
    style.use()
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(style.COL2, 2.35))
    # (a) branches
    G0 = (24 * S3 - 25) / 16
    x = np.linspace(-0.75**2 / (4 * G0), 1.0, 500)
    disc = np.sqrt(np.clip(0.5625 + 4 * x * G0, 0, None))
    a.plot(x, (0.75 + disc) / (4 * G0), color=style.THEORY, lw=1.0, zorder=2)
    xl = x[x <= 0]
    a.plot(xl, (0.75 - np.sqrt(np.clip(0.5625 + 4 * xl * G0, 0, None))) / (4 * G0), color=style.THEORY,
           lw=1.0, ls=(0, (3, 2)), zorder=2)
    folds = {}
    for mu in (1.3, 1.5, 2.0, 3.0):
        e, R, esn, Rsn = load_branch(mu, data)
        bt = beta(mu); folds[mu] = esn
        i = int(np.argmin(e))
        col = style.C_MU[mu]
        a.plot(e[:i + 1] / bt**2, R[:i + 1] / bt, color=col, lw=1.0, ls=(0, (3, 2)), zorder=3)
        a.plot(e[i:] / bt**2, R[i:] / bt, color=col, lw=1.0, zorder=3, label=rf"$\mu_r = {mu:g}$")
        a.plot(esn / bt**2, Rsn / bt, "o", ms=3.0, color=col, zorder=4)
    a.set_xlim(-0.52, 1.0); a.set_ylim(0, 1.0)
    a.set_xlabel(r"Reduced field $\varepsilon/\beta^2$")
    a.set_ylabel(r"Amplitude $k_c R/\beta$")
    a.legend(loc="lower right", handlelength=1.3)
    a.text(0.62, 0.60, r"$\beta \to 0$", fontsize=7, ha="left", va="top")
    # (b) A1 softening
    for mu in (1.3, 1.5, 2.0):
        t = load_table(mu, data)
        xs = np.array([r["eps"] - folds[mu] for r in t]); ys = np.array([r["w2_A1"] for r in t])
        o = np.argsort(xs)
        b.plot(xs[o], ys[o], "-o", color=style.C_MU[mu], lw=0.6, ms=3.6)
    b.set_xscale("log"); b.set_yscale("log")
    b.set_xlabel(r"Distance to saddle node $\varepsilon - \varepsilon_{\rm sn}$")
    b.set_ylabel(r"$\omega^2_{A_1}/(g k_c)$")
    # (c) B1 against the leading-order prediction
    c.axhline(1.0, color=style.THEORY, lw=1.0, zorder=1)
    for mu in (1.3, 1.5, 2.0):
        t = load_table(mu, data)
        xs = np.array([r["R"] for r in t])
        ys = np.array([r["w2_B1"] / (9 * beta(mu) * (1 + r["eps"]) * r["R"]) for r in t])
        o = np.argsort(xs)
        c.plot(xs[o], ys[o], "o", color=style.C_MU[mu], ms=3.6, zorder=3)
    cell = []
    for chi in (0.5, 1.0):
        an = json.load(open(os.path.join(data, f"hex_bands_analysis_chi{chi:g}_N24.json")))
        bd = json.load(open(os.path.join(data, f"hex_bands_chi{chi:g}_N24.json")))
        cell.append((1 + chi, bd["R1"], an["gamma_dynamic"]["B1"]))
    g2 = json.load(open(os.path.join(data, "hex_gamma_chi2.json")))
    b2 = json.load(open(os.path.join(data, "hex_bands_chi2_N30_gc.json")))
    cell.append((3.0, b2["R1"], np.array(b2["omega2"])[0, 5]))
    for mu, R, w2 in cell:
        c.plot(R, w2 / (9 * beta(mu) * R), "s", color=style.C_MU[mu], ms=3.8, zorder=3)
    c.set_xscale("log")
    c.set_xlim(0.028, 0.45); c.set_ylim(0, 1.15)
    style.plain_log_ticks(c.xaxis, [0.03, 0.1, 0.3])
    c.set_xlabel(r"Pattern amplitude $k_c R$")
    c.set_ylabel(r"$\omega^2_{B_1}\,/\,[9\beta(1+\varepsilon)\,g k_c^2 R]$")
    for ax, l in zip((a, b, c), "abc"):
        style.panel_label(ax, l, dx=-0.8)
    return fig


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "fig4_optical_modes.pdf")
    make_figure().savefig(out)
