"""Universal propagating-to-diffusive crossover of the spike-crystal phonons.

Lines: physical roots of  Omega^2 + 4 i Omega + 4 [sqrt(1 - i Omega) - 1] = Q^2
(rosensweig_ld.viscous).  Points: complex roots of the full viscous Bloch problem of
the toy model (data/toy_model/toy_viscous.csv), transverse and longitudinal phonons,
two viscosities.  Omega = omega / (nu k_p^2), Q = c q / (nu k_p^2).

usage: python figures/fig_viscous_crossover.py [CSV] [OUT.png]
"""
import os
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))
from rosensweig_ld import viscous as V  # noqa: E402

LINE = "#1F4E79"
PT = {"T": dict(marker="o"), "L": dict(marker="^")}
NUFACE = {0.005: "#D55E00", 0.01: "white"}


def _curves():
    Qs = np.geomspace(0.03, 30, 600)
    slow, fast, prop_re, prop_im = [], [], [], []
    Qc, _ = V.critical_point()
    for Q in Qs:
        r = V.universal_roots(Q)
        if Q < Qc:
            im = np.sort(-r.imag)
            slow.append(im[0]); fast.append(im[-1]); prop_re.append(np.nan); prop_im.append(np.nan)
        else:
            p = r[r.real >= 0][0]
            slow.append(np.nan); fast.append(np.nan); prop_re.append(p.real); prop_im.append(-p.imag)
    return Qs, np.array(slow), np.array(fast), np.array(prop_re), np.array(prop_im)


def make_figure(csv_path):
    import csv
    with open(csv_path) as fh:
        rows = list(csv.DictReader(fh))
    Qs, slow, fast, pre, pim = _curves()
    Qc, Oc = V.critical_point()
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.9))
    # (a) decay rate
    for y in (slow, fast, pim):
        a.plot(Qs, y, color=LINE, lw=1.4, zorder=2)
    a.plot(Qs, Qs**2 / 2, color="#6B6B6B", lw=0.9, ls=(0, (4, 3)), zorder=1)
    a.axhline(2.0, color="#6B6B6B", lw=0.9, ls=(0, (1, 2)), zorder=1)
    a.axvline(Qc, color="#6B6B6B", lw=0.7, zorder=0)
    a.text(0.035, 0.07, "diffusion  $Q^2/2$", fontsize=7, color="#6B6B6B")
    a.text(9.0, 2.4, "Lamb limit 2", fontsize=7, color="#6B6B6B", ha="center")
    a.text(Qc * 1.07, 6e-4, "$Q_c$ = 0.763", fontsize=7, color="#6B6B6B")
    # (b) oscillation frequency
    sel = Qs <= 12
    b.plot(Qs[sel], pre[sel], color=LINE, lw=1.4, zorder=2, label="universal equation")
    b.plot(Qs[sel], Qs[sel], color="#6B6B6B", lw=0.9, ls=(0, (4, 3)), zorder=1)
    b.axvline(Qc, color="#6B6B6B", lw=0.7, zorder=0)
    b.text(0.04, 1.0, "inviscid $\\Omega = Q$ (dashed)", fontsize=7, color="#6B6B6B")
    seen = set()
    for r in rows:
        Q = float(r["Q"]); re = float(r["Re_Omega_bloch"]); im = -float(r["Im_Omega_bloch"])
        nu = float(r["nu"]); pol = r["pol"]
        kw = dict(ms=4.2, mec="#222222", mew=0.7, mfc=NUFACE[nu], ls="none", zorder=3, **PT[pol])
        key = (pol, nu)
        lab = None
        if key not in seen:
            seen.add(key)
            lab = f"Bloch, {'transverse' if pol == 'T' else 'longitudinal'}, $\\nu$ = {nu:g}"
        a.plot(Q, im, **kw)
        if re > 1e-9:
            b.plot(Q, re, label=lab, **kw)
        else:
            b.plot([], [], label=lab, **kw)
    for ax in (a, b):
        ax.set_xscale("log")
        ax.set_xlabel("$Q = c\\,q/(\\nu k_p^2)$")
    a.set_yscale("log")
    a.set_ylim(3e-4, 5)
    a.set_ylabel("decay rate  $-\\mathrm{Im}\\,\\Omega$")
    b.set_ylabel("frequency  $\\mathrm{Re}\\,\\Omega$")
    b.set_ylim(-0.3, 12)
    a.set_title("Phonons turn diffusive below $Q_c$", loc="left")
    b.set_title("Oscillation only above $Q_c$", loc="left")
    b.legend(loc="upper left", fontsize=7, frameon=False, handlelength=1.4)
    for ax, letter in ((a, "a"), (b, "b")):
        ax.text(-0.18, 1.02, letter, transform=ax.transAxes, fontsize=10, fontweight="bold",
                va="bottom", ha="left")
    return fig


if __name__ == "__main__":
    csv_path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "data", "toy_model", "toy_viscous.csv")
    out = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "fig_viscous_crossover.png")
    fig = make_figure(csv_path)
    fig.savefig(out, dpi=400, bbox_inches="tight")
