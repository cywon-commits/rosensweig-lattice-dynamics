"""Fig. 1: the spike crystal, its Brillouin zone, and the four Gamma-point pattern modes.

Analytic (leading order): zeta_0 = 2R sum_j cos(k_j.x), |k_j| = k_c at 120 degrees.  The six
first-shell amplitudes split under C6v as A1 + E2 (moduli) and E1 + B1 (phases):
  A1  sum_j cos(k_j.x)                         breathing
  E2  2 cos(k_1.x) - cos(k_2.x) - cos(k_3.x)   quadrupolar (hexagon -> ridge)
  E1  u.grad zeta_0                            translation = the two acoustic phonons
  B1  sum_j sin(k_j.x)                         triad phase
No data files.

usage: python figures/fig1_modes.py [OUT.pdf]
"""
import os
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Polygon, Circle  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import style  # noqa: E402

S3 = np.sqrt(3.0)
KJ = np.array([[1.0, 0.0], [-0.5, S3 / 2], [-0.5, -S3 / 2]])
A_LAT = 4 * np.pi / S3                      # lattice constant, units 1/k_c


def hexagon(radius, angle0):
    a = np.deg2rad(angle0 + 60 * np.arange(6))
    return np.c_[radius * np.cos(a), radius * np.sin(a)]


def fields(L=1.25 * A_LAT, n=400):
    x = np.linspace(-L, L, n)
    X, Y = np.meshgrid(x, x)
    ph = [k[0] * X + k[1] * Y for k in KJ]
    c, s = [np.cos(p) for p in ph], [np.sin(p) for p in ph]
    z0 = c[0] + c[1] + c[2]
    modes = {
        r"$A_1$ breathing": c[0] + c[1] + c[2],
        r"$E_2$ quadrupolar": 2 * c[0] - c[1] - c[2],
        r"$E_1$ translation": -(KJ[0, 0] * s[0] + KJ[1, 0] * s[1] + KJ[2, 0] * s[2]),
        r"$B_1$ triad phase": s[0] + s[1] + s[2],
    }
    return L, z0, modes


def make_figure():
    style.use()
    L, z0, modes = fields()
    fig = plt.figure(figsize=(style.COL2, 2.72))
    gs = fig.add_gridspec(2, 5, width_ratios=[2.0, 2.0, 1, 1, 0.07])
    kw = dict(cmap="RdBu_r", vmin=-1, vmax=1, extent=[-L, L, -L, L], origin="lower",
              interpolation="bilinear", rasterized=True, aspect="equal")
    ws = hexagon(A_LAT / S3, 0)

    # (a) static pattern
    ax = fig.add_subplot(gs[:, 0])
    im = ax.imshow(z0 / np.abs(z0).max(), **kw)
    ax.add_patch(Polygon(ws, closed=True, fill=False, ec="k", lw=0.8))
    a1 = A_LAT * np.array([np.cos(np.pi / 6), np.sin(np.pi / 6)])
    a2 = A_LAT * np.array([0.0, 1.0])
    for v, lab, off in ((a1, r"$\mathbf{a}_1$", (0.6, -1.5)), (a2, r"$\mathbf{a}_2$", (-1.9, -0.6))):
        ax.annotate("", xy=v, xytext=(0, 0), arrowprops=dict(arrowstyle="-|>", lw=0.8, color="k",
                                                              shrinkA=0, shrinkB=0, mutation_scale=7))
        ax.text(v[0] + off[0], v[1] + off[1], lab, fontsize=8, ha="center", va="center")
    x0, y0 = -L + 0.9, -L + 0.9
    ax.plot([x0, x0 + 2 * np.pi], [y0, y0], color="k", lw=1.2, solid_capstyle="butt")
    ax.text(x0 + np.pi, y0 + 0.5, r"$\lambda_c = 2\pi/k_c$", fontsize=7, ha="center", va="bottom",
            bbox=dict(fc="white", ec="none", pad=0.6, alpha=0.85))
    ax.set_xticks([]); ax.set_yticks([])
    style.panel_title(ax, "a", r"Static crystal $\zeta_0$")

    # (b) reciprocal space
    ax = fig.add_subplot(gs[:, 1])
    ax.set_aspect("equal")
    ax.add_patch(Circle((0, 0), 1.0, fill=False, ec=style.GREY, lw=0.7, ls=(0, (3, 2))))
    bz = hexagon(1 / S3, 30)
    ax.add_patch(Polygon(bz, closed=True, fc="#E8EEF4", ec="k", lw=0.8))
    for j, k in enumerate(KJ):
        for sgn in (1, -1):
            ax.plot(*(sgn * k), "o", ms=3.6, color="k")
        ax.annotate("", xy=0.93 * k, xytext=(0, 0), arrowprops=dict(arrowstyle="-|>", lw=0.8, color="k",
                                                                    shrinkA=0, shrinkB=0, mutation_scale=7))
    ax.text(1.0, 0.16, r"$\mathbf{k}_1$", fontsize=8, ha="center")
    ax.text(-0.72, 0.9, r"$\mathbf{k}_2$", fontsize=8, ha="center")
    ax.text(-0.72, -0.98, r"$\mathbf{k}_3$", fontsize=8, ha="center")
    Mpt = np.array([0.5, 0.0]); Kpt = np.array([0.5, 0.5 / S3])
    ax.plot([0, Mpt[0], Kpt[0], 0], [0, Mpt[1], Kpt[1], 0], color=style.ACCENT, lw=1.2)
    for p, lab, off in (((0, 0), r"$\Gamma$", (-0.11, -0.13)), (Mpt, "M", (0.03, -0.15)), (Kpt, "K", (0.09, 0.07))):
        ax.plot(*p, "o", ms=2.6, color=style.ACCENT)
        ax.text(p[0] + off[0], p[1] + off[1], lab, fontsize=8, ha="center", va="center")
    ax.text(0.0, 1.07, r"$|\mathbf{k}| = k_c$", fontsize=7, color=style.GREY, ha="center", va="bottom")
    ax.set_xlim(-1.3, 1.3); ax.set_ylim(-1.3, 1.3)
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    style.panel_title(ax, "b", "Reciprocal space")

    # (c)-(f) pattern modes
    for (name, f), pos, lab in zip(modes.items(), ((0, 2), (0, 3), (1, 2), (1, 3)), "cdef"):
        ax = fig.add_subplot(gs[pos])
        ax.imshow(f / np.abs(f).max(), **kw)
        ax.add_patch(Polygon(ws, closed=True, fill=False, ec="k", lw=0.6))
        ax.set_xticks([]); ax.set_yticks([])
        style.panel_title(ax, lab, name)
    cax = fig.add_subplot(gs[:, 4])
    cb = fig.colorbar(im, cax=cax, ticks=[-1, 0, 1])
    cb.set_label(r"$\zeta_0$, $\delta\zeta$ (normalized)", fontsize=7)
    cb.outline.set_linewidth(0.5)
    return fig


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "fig1_modes.pdf")
    make_figure().savefig(out)
