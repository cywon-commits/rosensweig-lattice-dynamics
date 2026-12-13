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
| `test_hexcell.py` | nonlinear hexagonal-cell solver: stored chi = 0.5 state, D6 = C2v reduction, cycle contraction (M/M_c)^2 |

## Nonlinear static solver

`src/rosensweig_ld/hexcell.py`: hexagonal periodic cell, symmetry-reduced (D6 or C2v)
spectral collocation, surface-following Chebyshev layers with exact DtN closures,
field -> shape -> magnetization cycle with Anderson mixing, energy by path integral.
Field parameter r = M/M_c (far-field magnetization), not the package's eps.

Elastic constants at M = M_c (`scripts/hex_elastic.py` -> `data/hex_elastic.json`,
`figures/fig_hex_elasticity.py`):

| chi | k* | B/B_lead | mu/mu_lead | lambda/mu | nu |
| --- | --- | --- | --- | --- | --- |
| 0.5 | 0.995 | 0.953 | 0.970 | 0.965 | 0.325 |
| 1 | 0.958 | 0.828 | 0.889 | 0.864 | 0.302 |
| 2 | 0.891 | 0.701 | 0.741 | 0.891 | 0.308 |

Leading order: B = k*^2 <h^2>/4, mu = k*^2 <h^2>/8, Cauchy lambda = mu, nu = 1/3.
Details in `notes/symmetry_elasticity.md`.

## Next

Bloch eigenproblem around the hexcell state (deep-layer kinetic energy 1/2 int psi G(h) psi):
phonon bands omega_j(q) and Gamma-point stiffnesses in the strongly nonlinear regime;
see section 4 of the plan.
