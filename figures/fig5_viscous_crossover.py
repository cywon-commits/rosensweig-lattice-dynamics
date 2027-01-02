"""Fig. 5: universal propagating-to-diffusive crossover of the phonons.

Lines: physical roots (Re w > 0) of w^4 + 2 w^2 - 4 w + 1 + Q^2 = 0, Omega = i (w^2 - 1), i.e.
Omega^2 + 4i Omega + 4[sqrt(1 - i Omega) - 1] = Q^2, with Omega = omega/(nu k_p^2), Q = c q/(nu k_p^2).
Points: complex roots of the full viscous Bloch problem of the conserved toy model (hexagon,
eps = 0.005, gamma = 0.1), transverse and longitudinal phonons along Gamma-M, nu = 0.005 and 0.01
(data/toy_model/toy_viscous.csv, written by scripts/toy_viscous_crossover.py).

usage: python figures/fig5_viscous_crossover.py [OUT.pdf]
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
MARK = {"T": "o", "L": "^"}


def roots(Q):
    w = np.roots([1.0, 0.0, 2.0, -4.0, 1.0 + Q**2])
    w = w[w.real > 1e-12]
    return 1j * (w**2 - 1)


def critical():
    x = np.roots([1.0, 0.0, 1.0, -1.0])
    x = x[np.abs(x.imag) < 1e-12].real[0]
    return np.sqrt(4 * x - (1 + x**2) ** 2)


def make_figure(data=DATA):
    style.use()
    Qc = critical()
    with open(os.path.join(data, "toy_model", "toy_viscous.csv")) as fh:
        rows = list(csv.DictReader(fh))
    Qs = np.geomspace(0.05, 12, 500)
    slow, fast, pim, pre = (np.full(Qs.size, np.nan) for _ in range(4))
    for i, Q in enumerate(Qs):
        r = roots(Q)
        if Q < Qc:
            im = np.sort(-r.imag); slow[i], fast[i] = im[0], im[-1]
        else:
            p = r[r.real >= 0][0]; pre[i], pim[i] = p.real, -p.imag
    fig, (a, b) = plt.subplots(2, 1, figsize=(style.COL1, 4.1), sharex=True)
    for y in (slow, fast, pim):
        a.plot(Qs, y, color=style.THEORY, lw=1.0, zorder=2)
    a.plot(Qs, Qs**2 / 2, color=style.GREY, lw=0.9, ls=(0, (4, 2)), zorder=1)
    a.axhline(2.0, color=style.GREY, lw=0.9, ls=(0, (1, 1.5)), zorder=1)
    b.plot(Qs, pre, color=style.THEORY, lw=1.0, zorder=2)
    b.plot(Qs, Qs, color=style.GREY, lw=0.9, ls=(0, (4, 2)), zorder=1)
    for ax in (a, b):
        ax.axvline(Qc, color="#BBBBBB", lw=0.6, zorder=0)
    face = {0.005: None, 0.01: "white"}
    for r in rows:
        Q, re, im = float(r["Q"]), float(r["Re_Omega_bloch"]), -float(r["Im_Omega_bloch"])
        nu, pol = float(r["nu"]), r["pol"]
        col = style.DATA if pol == "T" else style.ACCENT
        kw = dict(marker=MARK[pol], ms=3.4, mec=col, mew=0.7, mfc=(face[nu] or col), ls="none", zorder=3)
        a.plot(Q, im, **kw)
        if re > 1e-9:
            b.plot(Q, re, **kw)
    a.set_xscale("log"); a.set_yscale("log")
    a.set_xlim(0.05, 12); a.set_ylim(1e-3, 8)
    b.set_ylim(0, 12)
    a.set_ylabel(r"Decay rate $-\mathrm{Im}\,\Omega$")
    b.set_ylabel(r"Frequency $\mathrm{Re}\,\Omega$")
    b.set_xlabel(r"Scaled wave number $Q = c\,q/(\nu k_c^2)$")
    a.text(0.075, 0.0135, r"diffusion, $Q^2/2$", fontsize=7, color=style.GREY, rotation=47,
           rotation_mode="anchor")
    a.text(0.062, 2.7, "Lamb limit, 2", fontsize=7, color=style.GREY, va="bottom")
    a.text(Qc * 1.08, 0.0014, r"$Q_c = 0.763$", fontsize=7, va="bottom")
    b.text(2.1, 4.6, r"inviscid, $\Omega = Q$", fontsize=7, color=style.GREY, ha="right")
    from matplotlib.lines import Line2D
    h = [Line2D([], [], color=style.THEORY, lw=1.0, label="universal equation"),
         Line2D([], [], ls="none", marker="o", ms=3.4, color=style.DATA, label="transverse"),
         Line2D([], [], ls="none", marker="^", ms=3.4, color=style.ACCENT, label="longitudinal"),
         Line2D([], [], ls="none", marker="s", ms=3.4, color="k", label=r"$\nu = 0.005$"),
         Line2D([], [], ls="none", marker="s", ms=3.4, mec="k", mfc="white", mew=0.7, label=r"$\nu = 0.01$")]
    b.legend(handles=h, loc="upper left", handletextpad=0.4)
    style.panel_label(a, "a", dx=-0.85)
    style.panel_label(b, "b", dx=-0.85)
    return fig


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "fig5_viscous_crossover.pdf")
    make_figure().savefig(out)
