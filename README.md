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
| `src/rosensweig_ld/` | flat-surface operator, cubic magnetic vertex, O(R) Bloch matrices, transmission-problem traction; spectral hexagonal cell (`lattice`), static solver with continuation (`static`), Bloch eigenproblem (`bloch`), conservative toy model (`toy`), full DN model with finite-mu magnetostatics (`dn`) |
| `tests/` | unit tests reproducing the analytic results (any new solver must keep these green) |
| `scripts/` | runs (`toy_phonons.py` -> `data/toy_phonons.npz`; `dn_phonons.py MU` -> `data/dn_phonons_muMU.npz`) |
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
| `test_toy_lattice.py` | spectral solver on the toy model: flat dispersion, Goldstone pair, Gamma labels E1/A1/E2/B1, (I-3) c_T and c_L = sqrt3 c_T on the stress-free lattice, triad-phase mode, saddle node with A1 softening (I-7) |

| `test_dn_model.py` | DN series vs exact harmonic trace; traction vs Rayleigh collocation; flat dispersion; Hessian/mobility symmetry; 1D Bragg gap and K-point Dirac levels from the full linearisation vs the O(R) theory; static hexagon near onset (Goldstone, (I-6)) |

## Solver structure

A model supplies `L(k)`, `mobility(k)`, and the pointwise nonlinear gradient/curvature;
`HexSolver` finds C6v-symmetric static states (Newton on one amplitude per orbit, mass
conserved, inversion fixes the translation gauge) and continues them in eps through
folds (pseudo-arclength); `bloch_eigs` diagonalises D^{1/2} U''(q) D^{1/2}. The DN model
model (`dn.py`) supplies the non-local versions: the Craig-Sulem DN operator, finite-mu
magnetostatics through [mu G(zeta) + G(-zeta)] xi = (H_i - H_o) G(-zeta) zeta, and U'' and
G(zeta0) on Bloch functions by forward-mode duals (value periodic, tangent at Bloch q).

Validity: the DN series converges for k_c R <~ 0.08 (k_c zeta_max <~ 0.55). For mu_r = 2 the
saddle node sits at k_c R ~ 0.08 and the stable branch lies beyond; mu_r = 1.3 and 1.5 have
their stable hexagons inside the range. Larger amplitudes need the boundary-integral DN.

## Toy-model result: the stress-free lattice (toy only, see below)

c_T^2 = L''(kp) G0(kp)/(8 rho) and c_L = sqrt3 c_T hold to 1e-3 when the cell wavenumber
kp is the stress-free one (energy per area minimal; `stress_free_kp`, kp ~ A_m/(2 sigma)
= kc (1 + eps)). On a cell pinned at kc the pre-stress L'(kc) = -2 eps couples strain to
amplitude: at gamma = 0.1, eps = 0.02, c_T^2 drops to 0.54 of the prediction and the
hexagons go unstable earlier. The "field-independent sound speed" therefore needs a
statement about wavenumber selection; with kp = kc (1 + eps), c_T^2 = sigma kp/(4 rho)
carries an O(eps) field dependence.

In the full DN model this does not carry over: there the stress-free kp stays within 0.4%
of kc along the stable branch (the magnetic cubic and quartic energies depend on kp and
cancel the shift of argmin L), and the pinned and stress-free lattices give nearly the same
c_T. See `data/dn_phonons_mu*.npz`.

## Next

Boundary-integral DN for amplitudes beyond the series (mu_r >= 2 upper branch), Newton-Krylov
in place of the dense Newton, finite depth (I-4), viscosity (I-5), and the C3v sector for
Theta != 0 (paper II).
