"""Elastic constants of the hexagonal Rosensweig crystal vs the leading-order (weakly nonlinear) theory.

Methods:
1. Hexagonal periodic cell (symmetry-reduced spectral collocation), deep linear ferrofluid, M = M_c, chi = 0.5, 1, 2.
2. Stress-free k* from the minimum of the energy per area over an isotropic dilation scan; B = k*^2 f''(k*)/4.
3. At k*, area-preserving pure shear e = +-0.02, +-0.04 (C2v cell, internal relaxation); f = f0 + 2 mu s^2 + c3 s^3, s = ln(1+e).
4. Leading order: mu = k*^2 <h^2>/8, B = k*^2 <h^2>/4, lambda = mu; <h^2> from the computed state.
5. Open diamonds: bulk ratios of the axisymmetric Wigner-Seitz cell (explorations/elastic_ws).
Data: data/hex_elastic.json (scripts/hex_elastic.py).
"""
import json
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
R = json.loads((ROOT / "data" / "hex_elastic.json").read_text())
chis = [0.5, 1.0, 2.0]
ramp = ['#9ecae1', '#4292c6', '#08306b']
mk = ['o', 's', '^']
plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 7,
                     "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False,
                     "axes.spines.right": False, "legend.frameon": False, "axes.titlelocation": "left"})

fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.6), gridspec_kw=dict(wspace=0.75))
ss = np.linspace(-0.045, 0.045, 100)
for chi, col, m in zip(chis, ramp, mk):
    d = R[str(chi)]; norm = d['kstar']**2*d['h2']
    s = np.log(1 + np.array([x[0] for x in d['shear']])); f = np.array([x[1] for x in d['shear']])
    q = np.polyfit(s, f, 3)
    ax[0].plot(s, (f - f[2])/norm*1e3, m, color=col, ms=4.5, label=f'χ = {chi:g}', zorder=3)
    ax[0].plot(ss, (np.polyval(q, ss) - np.polyval(q, 0))/norm*1e3, '-', color=col, lw=1)
ax[0].plot(ss, ss**2/4*1e3, '--', color='#6B6B6B', lw=1, label='leading order', zorder=1)
ax[0].set_xlabel('pure shear  ln(1+e)'); ax[0].set_ylabel(r'$\Delta f\,/\,(k^{*2}\langle h^2\rangle)$  [$10^{-3}$]')
ax[0].set_xticks([-0.04, 0, 0.04]); ax[0].set_xticklabels(['−0.04', '0', '0.04'])
ax[0].set_title('Shear cost below theory'); ax[0].legend(loc='upper center', handlelength=1.4)
ax[0].set_ylim(-0.03, 0.72)

x = np.array(chis)
Br = [R[str(c)]['B']/R[str(c)]['B_lead'] for c in chis]
Mr = [R[str(c)]['mu']/R[str(c)]['mu_lead'] for c in chis]
ax[1].axhline(1, color='#6B6B6B', lw=0.8, ls='--')
ax[1].plot(x, Mr, 's-', color='#d95f02', ms=4.5, lw=1.2, label='shear μ')
ax[1].plot(x, Br, 'o-', color='#1b9e77', ms=4.5, lw=1.2, label='bulk B')
ax[1].plot(x, [0.999, 0.762, 0.654], 'D', mfc='white', mec='#1b9e77', ms=4.5, label='bulk B, axisym. cell')
ax[1].set_xlabel('susceptibility χ'); ax[1].set_ylabel('modulus / leading order')
ax[1].set_title('Softer than theory')
ax[1].set_ylim(0.55, 1.22); ax[1].set_xlim(0.3, 2.2); ax[1].set_xticks([0.5, 1, 2])
ax[1].legend(loc='upper right', handlelength=1.4)

cr = [R[str(c)]['cauchy'] for c in chis]
ax[2].axhline(1, color='#6B6B6B', lw=0.8, ls='--')
ax[2].text(2.5, 1.005, 'Cauchy λ = μ', ha='right', va='bottom', fontsize=7, color='#6B6B6B')
ax[2].plot(x, cr, 'o-', color='#08306b', ms=4.5, lw=1.2)
for xi, yi, c, (dx, dy) in zip(x, cr, chis, ((6, -12), (-4, -13), (6, 6))):
    ax[2].annotate(f"ν = {R[str(c)]['poisson']:.2f}", (xi, yi), xytext=(dx, dy), textcoords='offset points',
                   ha='left', fontsize=7)
ax[2].set_xlabel('susceptibility χ'); ax[2].set_ylabel('Lamé ratio λ/μ')
ax[2].set_title('Cauchy relation broken')
ax[2].set_ylim(0.80, 1.04); ax[2].set_xlim(0.3, 2.6); ax[2].set_xticks([0.5, 1, 2])
for a_, l in zip(ax, 'abc'):
    a_.text(-0.18, 1.02, l, transform=a_.transAxes, fontweight='bold', fontsize=10, va='bottom')
fig.savefig(pathlib.Path(__file__).with_name("hex_elasticity.png"), dpi=300, bbox_inches="tight")
