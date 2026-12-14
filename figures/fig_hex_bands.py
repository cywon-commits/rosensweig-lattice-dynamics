"""Bands of the nonlinear hexagonal Rosensweig crystal at M = M_c.

Methods:
1. Equilibrium hexagon (hexcell, D6-reduced) at the stress-free lattice k* for chi = 0.5, 1, 2; full grid N = 24, Nz = 12.
2. Bloch Hessian K_q and hydrodynamic DtN G_q by exact linearization (hexbloch); omega^2 = eig(G_q K_q) along Gamma-M-K-Gamma.
3. Grey: flat surface at the critical field folded into the same zone, omega^2 = k (k - 1)^2, k = |G + q|.
4. Gamma levels classified by C6v characters; amplitude-equation curves lambda = 2 kappa (weakly nonlinear) for comparison.
5. Sound speeds: band slopes at |q| ~ 0.02 vs elasticity c_T^2 = mu/rho_eff, c_L^2 = (B + mu)/rho_eff with the exact
   Goldstone mass rho_eff = <grad h . G0^+ grad h>/2; dashed: leading order c_T = sqrt(k*)/2 (field-independent).
Data: data/hex_bands_chi*_N24.json, data/hex_bands_analysis_chi*_N24.json, data/hex_bands_chi2_N30_gc.json,
data/hex_gamma_chi2.json, data/hex_gamma_conv_chi2.json, data/hex_elastic.json. chi = 2 bands: N = 30 with the acoustic-sum-rule (Goldstone) correction.
"""
import json
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
D = ROOT / "data"
CHIS = (0.5, 1.0, 2.0)
BAND_CHIS = (0.5, 1.0, 2.0)     # chi = 2: N = 30 with the Goldstone (acoustic-sum-rule) correction
G2 = json.loads((D / "hex_gamma_chi2.json").read_text())
GC = [r for r in json.loads((D / "hex_gamma_conv_chi2.json").read_text()) if r['N'] >= 30]   # N = 30..48, Nz = 14
G2LEV = {irr: [r['low'][k] for r in GC] for irr, k in (('A1', 2), ('E2', 3), ('B1', 5))}
NB = 8
plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 7,
                     "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False,
                     "axes.spines.right": False, "legend.frameon": False, "axes.titlelocation": "left"})


def load(chi):
    if chi == 2.0:
        p = D / "hex_bands_chi2_N30_gc.json"
        return json.loads(p.read_text()), None, 30
    for N in (24, 18):
        p = D / f"hex_bands_chi{chi:g}_N{N}.json"
        if p.exists():
            a = D / f"hex_bands_analysis_chi{chi:g}_N{N}.json"
            return json.loads(p.read_text()), (json.loads(a.read_text()) if a.exists() else None), N
    raise FileNotFoundError(chi)


def flat_ref(b, qs):
    b1, b2 = np.array(b[0]), np.array(b[1])
    out = []
    for q in qs:
        ks = np.array([np.linalg.norm(q + m*b1 + n*b2) for m in range(-4, 5) for n in range(-4, 5)])
        w2 = ks*(ks - 1)**2
        out.append(np.sort(w2)[:NB])
    return np.array(out)


fig = plt.figure(figsize=(7.2, 5.2))
gs = fig.add_gridspec(2, 6, hspace=0.55, wspace=1.4)
axb = [fig.add_subplot(gs[0, 2*i:2*i + 2]) for i in range(3)]
for ax, chi, l in zip(axb, BAND_CHIS, 'abc'):
    d, a, N = load(chi)
    s = np.array(d['s'])/np.linalg.norm(d['b1'])
    w2 = np.array([np.sort(np.r_[0.0, w])[:NB] if lb == 'G' and i == 0 else np.array(w[:NB])
                   for i, (w, lb) in enumerate(zip(d['omega2'], d['labels']))])   # Gamma: add the q->0 limit of the gravity (G = 0) band
    q = np.array(d['q'])
    # dense flat reference along the same path
    qq, ss = [], []
    for i in range(len(q) - 1):
        for t in np.linspace(0, 1, 30, endpoint=False):
            qq.append(q[i] + t*(q[i + 1] - q[i])); ss.append(s[i] + t*(s[i + 1] - s[i]))
    fr = flat_ref((d['b1'], d['b2']), qq)
    for j in range(NB):
        ax.plot(ss, np.sqrt(np.clip(fr[:, j], 0, None)), color='#BBBBBB', lw=0.7, zorder=1)
    ws = np.sign(w2)*np.sqrt(np.abs(w2))
    for j in range(NB):
        ax.plot(s, ws[:, j], '-', color='#08306b', lw=1.1, marker='o', ms=2.2, zorder=3)
    ticks = [s[i] for i, lb in enumerate(d['labels']) if lb] + [s[-1] + np.linalg.norm(q[-1])/np.linalg.norm(d['b1'])]
    for x in ticks:
        ax.axvline(x, color='#DDDDDD', lw=0.6, zorder=0)
    ax.set_xticks(ticks); ax.set_xticklabels(['Γ', 'M', 'K', 'Γ'])
    ax.set_xlim(0, ticks[-1]); ax.set_ylim(-0.03, 0.85)
    ax.set_title(f'χ = {chi:g}  (tip {d["tip"]:.2f} $l_c$)' + ('*' if chi == 2.0 else ''))
    if chi == 0.5:
        ax.set_ylabel(r'$\omega\ [\sqrt{g/l_c}]$')
    ax.text(-0.25, 1.04, l, transform=ax.transAxes, fontweight='bold', fontsize=10)
h1, = axb[0].plot([], [], color='#08306b', marker='o', ms=2.2, label='nonlinear crystal (N = 24; *N = 30, acoustic sum rule)')
h2, = axb[0].plot([], [], color='#BBBBBB', label='flat surface at the same field, folded')
fig.legend(handles=[h1, h2], loc='upper center', ncol=2, bbox_to_anchor=(0.5, 1.0), handlelength=1.6)

# Gamma irreps
ax = fig.add_subplot(gs[1, 0:3])
cols = {'A1': '#1b9e77', 'E2': '#d95f02', 'B1': '#7570b3'}
for irr, c in cols.items():
    xs, ys = [], []
    for chi in (0.5, 1.0):
        d, a, N = load(chi)
        xs.append(chi); ys.append(a['gamma_dynamic'][irr])
    xs.append(2.0); ys.append(G2LEV[irr][-1])                      # N = 48
    ax.plot(xs, ys, 'o-', color=c, ms=4, lw=1.2, label=f'{irr}')
    ax.plot([2.0, 2.0], [min(G2LEV[irr]), max(G2LEV[irr])], '-', color=c, lw=3, alpha=0.35)
xx = np.linspace(0.25, 0.8, 30)
d0, a0, _ = load(0.5)
A = 2*d0['R1']
for irr, c in cols.items():
    if a0:
        ax.plot([0.5], [a0['gamma_wnl_2kappa'][irr]], 'x', color=c, ms=5)
ax.plot([], [], 'x', color='#6B6B6B', label='amplitude eq. (2κ)')
ax.set_xlabel('susceptibility χ'); ax.set_ylabel(r'$\omega^2$ at Γ  [$g/l_c$]')
ax.plot([], [], '-', color='#6B6B6B', lw=3, alpha=0.35, label='spread, N = 30–48')
ax.set_xticks(CHIS); ax.set_ylim(0, 0.85); ax.set_title('Optical modes stiffen with spike height')
ax.legend(loc='upper left', ncol=2, handlelength=1.2)
ax.text(-0.14, 1.04, 'd', transform=ax.transAxes, fontweight='bold', fontsize=10)

# sound speeds
ax = fig.add_subplot(gs[1, 3:6])
for key, c, m, lab in (('T', '#08306b', 'o', 'transverse'), ('L', '#d95f02', 's', 'longitudinal')):
    xs, num, ela, lead = [], [], [], []
    for chi in CHIS:
        i = 0 if key == 'T' else 1
        if chi != 2.0:
            d, a, N = load(chi)
            num.append(0.5*(a['c_GM'][i] + a['c_GK'][i]))
        else:
            d, _, _ = load(chi); a = G2
            q = np.array(d['q']); w = np.array(d['omega2'])
            cs = []
            for i1, i2 in ((1, 2), (len(q) - 1, len(q) - 2)):
                q1, q2 = np.linalg.norm(q[i1]), np.linalg.norm(q[i2])
                cs.append(np.sqrt(max((w[i2][i] - w[i1][i])/(q2**2 - q1**2), 0)))
            num.append(np.mean(cs))
        xs.append(chi)
        ela.append(a[f'c{key}_elastic']); lead.append(a[f'c{key}_lead'])
    ax.plot(xs, num, m, color=c, ms=5, mfc='white')
    ax.plot(xs, ela, '-', color=c, lw=1.2)
    ax.plot(xs, lead, '--', color=c, lw=0.9)
    ax.text(2.08, ela[-1], f'$c_{key}$', color=c, va='center', fontsize=9)
ax.plot([], [], 'o', color='#6B6B6B', mfc='white', ms=5, label='band slope')
ax.plot([], [], '-', color='#6B6B6B', lw=1.2, label='elasticity, exact Goldstone mass')
ax.plot([], [], '--', color='#6B6B6B', lw=0.9, label='leading order (field-free)')
ax.set_xlabel('susceptibility χ'); ax.set_ylabel(r'sound speed  [$\sqrt{g l_c}$]')
ax.set_xticks(CHIS); ax.set_ylim(0.38, 0.92); ax.set_xlim(0.35, 2.25); ax.set_title('Sound speed nearly field-independent')
ax.legend(loc='center left', fontsize=6.5, handlelength=1.6, bbox_to_anchor=(0.0, 0.53))
ax.text(-0.14, 1.04, 'e', transform=ax.transAxes, fontweight='bold', fontsize=10)
fig.savefig(pathlib.Path(__file__).with_name("hex_bands.png"), dpi=300, bbox_inches="tight")
