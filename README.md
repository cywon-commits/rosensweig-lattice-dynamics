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
| `notes/` | derivation and results notes (Korean): self-consistent cycle, symmetry, elasticity |
| `explorations/` | self-contained exploratory codes with their results (2D cycle, weakly nonlinear, axisymmetric cells) |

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
| `test_hexbloch.py` | Bloch linearization: flat surface L(k), G = |k|; q = 0 Hessian vs finite differences; Goldstone zero modes |
| `test_hexcell.py` | nonlinear hexagonal-cell solver: stored chi = 0.5 state, D6 = C2v reduction, cycle contraction (M/M_c)^2 |

## Nonlinear static solver

`src/rosensweig_ld/hexcell.py`: hexagonal periodic cell, symmetry-reduced (D6 or C2v)
spectral collocation, surface-following Chebyshev layers with exact DtN closures,
field -> shape -> magnetization cycle with Anderson mixing, energy by path integral.
Field parameter r = M/M_c (far-field magnetization); eps = r^2 - 1 is the package's eps
(L = (k - 1)^2 - 2 eps k in both).

Elastic constants at M = M_c (`scripts/hex_elastic.py` -> `data/hex_elastic.json`,
`figures/fig_hex_elasticity.py`):

| chi | k* | B/B_lead | mu/mu_lead | lambda/mu | nu |
| --- | --- | --- | --- | --- | --- |
| 0.5 | 0.995 | 0.953 | 0.970 | 0.965 | 0.325 |
| 1 | 0.958 | 0.828 | 0.889 | 0.864 | 0.302 |
| 2 | 0.891 | 0.701 | 0.741 | 0.891 | 0.308 |

Leading order: B = k*^2 <h^2>/4, mu = k*^2 <h^2>/8, Cauchy lambda = mu, nu = 1/3.
Details in `notes/symmetry_elasticity.md`.

## Nonlinear bands

`src/rosensweig_ld/hexbloch.py`: exact linearization of the hexcell discretization in a Bloch
sector (shifted spectral operators for the perturbation), giving the Hessian K_q and the
hydrodynamic DtN G_q of the deformed surface; omega^2 = eig(G_q K_q). Checked against a 2x2
supercell finite difference at M (1e-6), exact harmonic solutions for G, the flat surface,
and the Goldstone zero modes (`tests/test_hexbloch.py`).

`scripts/hex_bands.py` -> `data/hex_bands_chi*_N*.json`; `scripts/hex_bands_analysis.py`
(C6v classification at Gamma, sound speeds, K/M degeneracies); `figures/fig_hex_bands.py`.
Results at M = M_c, N = 24 (chi = 2: Gamma only, `data/hex_gamma_chi2.json`):

| chi | omega^2 Gamma A1 / E2 / B1 | c_T band / elastic / leading | c_L band / elastic / leading |
| --- | --- | --- | --- |
| 0.5 | 0.051 / 0.098 / 0.145 | 0.487 / 0.488 / 0.499 | 0.827 / 0.841 / 0.864 |
| 1 | 0.164 / 0.283 / 0.360 | 0.471 / 0.472 / 0.489 | 0.785 / 0.800 / 0.847 |
| 2 | 0.23 / 0.49 / 0.59 | - / 0.451 / 0.472 | - / 0.766 / 0.817 |

Elastic speeds use c^2 = modulus / rho_eff with the exact Goldstone mass
rho_eff = <grad h . G(h)^+ grad h>/2. At chi = 2 the translation sector is not resolved at
N <= 24 (`scripts/hex_gamma_convergence.py`); the optical Gamma levels are stable to 2-4 %.
Details in `notes/symmetry_elasticity.md`, section 5.

## Next

Higher resolution (dealiasing or N >= 30 with a matrix-free solver) for chi >= 2; K-point
three-wave coupling beyond O(R); viscous damping of the bands.
