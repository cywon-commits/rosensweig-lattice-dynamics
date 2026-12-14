"""K-point two-triplet theory: levels order by order, and the Theta-Dirac mass.

Methods:
1. Nonlinear hexagon at M = M_c (k* lattice); exact Bloch K and G at K projected on plane waves (scripts/kpoint_theory.py).
2. Order by order: vertices from prescribed patterns s*zeta1 (first shell) and s*zeta_r (higher shells) by central differences;
   O(R) = flat + first-order vertices, O(R^2) = + second-order vertex and first-order higher shells.
3. Two-triplet model (a: |k| = 1/sqrt3, b: 2/sqrt3) by exact Schur reduction; Dirac mass per Theta from the first-order formula
   m/Theta = (2/sqrt3)|alpha^2 tau_a - 2 beta^2 tau_b + 2 alpha beta tau_ab| / v^T M_E v (checked against direct diagonalization).
4. Single-triplet O(R) reference: m/Theta = (2/sqrt3) t_K (repository formula t_K_prediction with the measured R1).
Data: data/kpoint_theory_chi0.5.json, data/kpoint_dirac.json.
"""
import json
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
D = ROOT / "data"
plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 7,
                     "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False,
                     "axes.spines.right": False, "legend.frameon": False, "axes.titlelocation": "left"})
th = json.loads((D / "kpoint_theory_chi0.5.json").read_text())
dr = json.loads((D / "kpoint_dirac.json").read_text())

fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.7), gridspec_kw=dict(wspace=0.75, width_ratios=[1.1, 1, 1]))
# (a) levels by order
cA, cE = '#1b9e77', '#d95f02'
for x, var in enumerate(('O(R)', 'O(R^2)', 'exact')):
    lv = np.array(th[var]['levels_full'][:6])
    i = 0
    while i < 6:
        j = i + 1
        while j < 6 and abs(lv[j] - lv[i]) < 1e-6:
            j += 1
        deg = j - i
        ax[0].plot([x - 0.28, x + 0.28], [lv[i]]*2, '-', color=cE if deg == 2 else cA, lw=2.2 if deg == 2 else 1.4)
        i = j
ax[0].plot([], [], '-', color=cA, lw=1.4, label='A₁ singlet'); ax[0].plot([], [], '-', color=cE, lw=2.2, label='E doublet')
ax[0].axhline(0, color='#BBBBBB', lw=0.6)
ax[0].set_xticks([0, 1, 2]); ax[0].set_xticklabels(['O(R)', 'O(R²)', 'nonlinear'])
ax[0].set_ylabel(r'$\omega^2$ at K  [$g/l_c$]'); ax[0].set_xlim(-0.5, 2.5)
ax[0].set_title('K levels (χ = 0.5)', fontsize=8.5)
ax[0].legend(loc='lower right', handlelength=1.4)
ax[0].text(-0.3, 1.04, 'a', transform=ax[0].transAxes, fontweight='bold', fontsize=10)

# (b) Dirac mass per Theta
chis = [0.5, 1.0]; keys = ['0.5:24', '1.0:24']
up = [dr[k]['exact']['upper']['mass_per_Theta'] for k in keys]
lo = [dr[k]['exact']['lower']['mass_per_Theta'] for k in keys]
st = [dr[k]['single_triplet_OR']['mass_per_Theta'] for k in keys]
ax[1].plot(chis, up, 'o-', color='#7570b3', ms=4.5, lw=1.2, label='upper doublet (two triplets)')
ax[1].plot(chis, lo, 's-', color='#1b9e77', ms=4.5, lw=1.2, label='lower doublet (two triplets)')
ax[1].plot(chis, st, '--', color='#6B6B6B', lw=1.0, marker='x', ms=5, label='single triplet, O(R)')
ax[1].set_xlabel('susceptibility χ'); ax[1].set_ylabel(r'Dirac mass $m/\Theta$  [$g/l_c$]')
ax[1].set_xticks(chis); ax[1].set_xlim(0.35, 1.15)
ax[1].set_title('Dirac mass not suppressed', fontsize=8.5)
ax[1].set_ylim(0, 0.31)
ax[1].legend(loc='upper left', handlelength=1.6)
ax[1].text(-0.3, 1.04, 'b', transform=ax[1].transAxes, fontweight='bold', fontsize=10)

# (c) contributions to the upper-doublet mass (numerator terms)
w = 0.25
for k, (lab, c) in enumerate((('a', '#7570b3'), ('b', '#1b9e77'), ('ab', '#d95f02'))):
    vals = [dr[key]['exact']['upper']['weights'][lab] for key in keys]
    ax[2].bar(np.arange(2) + (k - 1)*w, vals, width=w, color=c, label={'a': 'α²τ_a', 'b': '−2β²τ_b', 'ab': '2αβτ_ab'}[lab])
ax[2].axhline(0, color='#6B6B6B', lw=0.6)
ax[2].set_xticks([0, 1]); ax[2].set_xticklabels(['χ = 0.5', 'χ = 1'])
ax[2].set_ylabel('numerator terms  [$g/l_c$]')
ax[2].set_title('Upper doublet: terms add', fontsize=8.5)
ax[2].legend(loc='lower left', handlelength=1.2)
ax[2].text(-0.3, 1.04, 'c', transform=ax[2].transAxes, fontweight='bold', fontsize=10)
fig.savefig(pathlib.Path(__file__).with_name("kpoint_theory.png"), dpi=300, bbox_inches="tight")
