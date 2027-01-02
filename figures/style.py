"""Common style of the paper figures. Every figure script imports this and calls use().

Figures are produced at their final width (APS single column 3.375 in, double column 7.0 in)
so that the font sizes set here are the printed sizes: labels 8 pt, ticks and legends 7 pt.
Units in all figures: lengths 1/k_c, k_c = sqrt(rho g/sigma); speeds (g sigma/rho)^(1/4);
frequencies sqrt(g k_c).  R is the first-shell amplitude, zeta_0 = sum_j 2R cos(k_j.x) + ...
"""
import matplotlib as mpl

COL1, COL2 = 3.375, 7.0

# one colour per permeability, the same in every figure (Okabe-Ito based, >= 3:1 on white)
C_MU = {1.3: "#0072B2", 1.5: "#009E73", 2.0: "#D55E00", 3.0: "#7B3294"}
THEORY = "#000000"       # analytic predictions: black lines
GREY = "#6B6B6B"         # guides, secondary annotations
DATA = "#1F4E79"         # single-series numerical data
ACCENT = "#D55E00"       # second series where two are compared


def use():
    mpl.rcParams.update({
        "font.family": "DejaVu Sans", "mathtext.fontset": "dejavusans",
        "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8,
        "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
        "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "xtick.minor.width": 0.5, "ytick.minor.width": 0.5,
        "xtick.major.size": 3, "ytick.major.size": 3, "xtick.minor.size": 1.8, "ytick.minor.size": 1.8,
        "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
        "lines.linewidth": 1.0, "lines.markersize": 3.6, "legend.frameon": False,
        "legend.handlelength": 1.6, "legend.borderaxespad": 0.3, "legend.labelspacing": 0.3,
        "pdf.fonttype": 42, "ps.fonttype": 42, "savefig.dpi": 600, "figure.dpi": 150,
        "figure.constrained_layout.use": True,
    })


def plain_log_ticks(axis, ticks):
    """Log axis with the given major ticks as plain decimals and unlabeled minor ticks."""
    from matplotlib.ticker import FixedLocator, FixedFormatter, NullFormatter
    axis.set_major_locator(FixedLocator(ticks))
    axis.set_major_formatter(FixedFormatter([f"{t:g}" for t in ticks]))
    axis.set_minor_formatter(NullFormatter())


def panel_title(ax, s, title, pad=3.0):
    """'(a) Title' left-aligned above an axes without axis labels (maps, schematics)."""
    ax.set_title(f"({s}) {title}", loc="left", fontsize=8, pad=pad)


def panel_label(ax, s, dx=-0.5, dy=4.0):
    """'(a)' above the top-left corner of the axes; dx in units of the y-label offset (pt/40)."""
    ax.annotate(f"({s})", xy=(0, 1), xycoords="axes fraction", xytext=(dx * 40, dy),
                textcoords="offset points", ha="left", va="bottom", fontsize=8)
