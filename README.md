# rosensweig-lattice-dynamics

Paper I of a two-paper series on the Rosensweig spike crystal of a ferrofluid:
inertial phonons, field-independent sound speed, and the propagating-to-diffusive
crossover. Paper II (wave bands and the triad-phase Dirac mass) lives in
`cywon-commits/rosensweig-wave-crystal` and imports the solver from this repository.

- Research plan (stages 0-7): https://claude.ai/artifact/WpF5ZQ7AMCREF3baCSaCU1
- Derivation notes: https://claude.ai/artifact/62HNvjbG7eDjGpnjvR1t7X

## Model

Deep layer, inviscid Hamiltonian surface dynamics (Zakharov variables,
Craig-Sulem Dirichlet-Neumann expansion), linear magnetization mu_r.
Units rho = g = sigma = 1 (k_c = 1); reduced field eps via A_m = 2 sqrt(rho g sigma)(1 + eps).

## Layout

| Folder | Contents |
| --- | --- |
| `src/rosensweig_ld/` | flat-surface operator, cubic magnetic vertex, O(R) Bloch matrices, transmission-problem traction |
| `tests/` | unit tests reproducing the analytic results (any new solver must keep these green) |
| `scripts/` | runs |
| `data/` | outputs (NPZ) with parameters, seeds, commit hash |
| `figures/` | one script per paper figure |
| `manuscript/` | REVTeX source |

## Tests

```
pip install -e ".[test]"
pytest
```

| Test | Checks |
| --- | --- |
| `test_magnetic_traction.py` | finite-mu cubic vertex = beta x (mu -> inf vertex), residual O(zeta^3) |
| `test_bragg_gap_1d.py` | 1D Bragg gap g k_c^2 R [1/4 - eps + beta (1 + eps)] |
| `test_kpoint_dirac.py` | C3v Dirac doublet at Theta = 0; gap 2 sqrt3 t sin(Theta/3) |

## Next

The nonlinear static solver (boundary-integral magnetostatics, Newton-Krylov with
continuation in eps) and the Bloch eigenproblem around it; see section 4 of the plan.

## Paper figures (branch `paper1-figures`)

All figure scripts import `figures/style.py` (final-size fonts, colours per mu_r, Type 42 fonts)
and write a vector PDF next to themselves. Captions, the claim list and the number map are in
`manuscript/figure_captions.md`.

| Figure | Command | Reads |
| --- | --- | --- |
| Fig. 1 | `python figures/fig1_modes.py` | nothing (analytic) |
| Fig. 2 | `python figures/fig2_sound_speed.py` | `data/bem_speed_scan_mu3.csv`, `data/dn_phonons_mu1.3.npz`, `dn_phonons_mu1.5.npz`, `dn_phonons_mu2_mapped_n6*.npz`, `hex_bands_analysis_chi{0.5,1}_N24.json`, `hex_bands_chi{0.5,1}_N24.json`, `hex_gamma_chi2.json`, `hex_bands_chi2_N30_gc.json`, `bem_speeds_mu3_n16_p1.4.npz` |
| Fig. 3 | `python figures/fig3_bands.py` | `data/hex_bands_chi1_N24.json` |
| Fig. 4 | `python figures/fig4_optical_modes.py` | the Fig. 2 files and `data/bem_branch_mu3_n16_p1.4.npz` |
| Fig. 5 | `python figures/fig5_viscous_crossover.py` | `data/toy_model/toy_viscous.csv` |
| Fig. 6 (appendix) | `python figures/fig6_fold_softening.py` | `data/toy_model/fold_softening.csv` |
| Fig. 7 (appendix) | `python figures/fig7_ridge_dispersion.py` | `data/toy_ridge/ridge_dispersion.csv` |

The data files on this branch are byte-identical copies from the branches that produce them
(`claude/loving-albattani-fp5hcu`: `dn_*`, `bem_*`; `static-solver-elasticity`: `hex_*`;
`toy-model-viscous-crossover`: `toy_model/`), at the same paths.
