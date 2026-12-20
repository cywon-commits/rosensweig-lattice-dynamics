"""Fig. 7 (appendix): the ridge crystal is a two-dimensional smectic.

Points: Bloch eigenvalue omega^2 of the phase mode of the stress-free ridge state of the conserved
toy model (eps = 0.02, gamma = 0, g4 = 1; data/toy_ridge/ridge_dispersion.csv, written by
scripts/toy_ridge_dispersion.py on the branch toy-ridge-smectic), for q across and along the
ridges.  Lines: omega^2 = k_p q^2 (across) and omega^2 = q^4/(4 k_p) (along), no adjusted parameter.
Along the ridges the two smallest q are not drawn: omega^2 < 1e-10 is below the accuracy of the
eigenvalue (relative deviation 4 % at q = 0.002).

usage: python figures/fig7_ridge_dispersion.py [OUT.pdf]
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


def make_figure(data=DATA):
    style.use()
    with open(os.path.join(data, "toy_ridge", "ridge_dispersion.csv")) as fh:
        rows = list(csv.DictReader(fh))
    kp = float(rows[0]["kp"])
    fig, ax = plt.subplots(figsize=(style.COL1, 2.6))
    q = np.geomspace(2e-3, 0.5, 100)
    ax.plot(q, kp * q**2, color=style.THEORY, lw=1.0, zorder=2)
    ax.plot(q, q**4 / (4 * kp), color=style.THEORY, lw=1.0, zorder=2)
    for d, mk, col in (("x", "o", style.DATA), ("y", "^", style.ACCENT)):
        sel = [(float(r["q"]), float(r["w2"])) for r in rows if r["direction"] == d and float(r["w2"]) > 1e-10]
        ax.plot(*zip(*sel), ls="none", marker=mk, ms=3.4, mew=0.7, mec=col, mfc=col, zorder=3)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(1.6e-3, 0.62); ax.set_ylim(1e-10, 1)
    ax.set_xlabel(r"Wave number $q$")
    ax.set_ylabel(r"Squared frequency $\omega^2$")
    ax.text(0.012, 6e-4, "across ridges,\n" + r"$\omega^2 = k_p q^2$", color=style.DATA, fontsize=7,
            ha="right", va="bottom")
    ax.text(0.03, 1.2e-9, "along ridges,\n" + r"$\omega^2 = q^4/4k_p$", color=style.ACCENT, fontsize=7,
            ha="left", va="bottom")
    return fig


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "fig7_ridge_dispersion.pdf")
    make_figure().savefig(out)
