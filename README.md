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
| `src/rosensweig_ld/` | flat-surface operator, cubic magnetic vertex, O(R) Bloch matrices, transmission-problem traction; spectral hexagonal cell (`lattice`), static solver with continuation (`static`), Bloch eigenproblem (`bloch`), conservative toy model (`toy`), full DN model with finite-mu magnetostatics (`dn`), non-perturbative mapped Fourier-Chebyshev DN solver (`mapped`) |
| `tests/` | unit tests reproducing the analytic results (any new solver must keep these green) |
| `scripts/` | runs (`toy_phonons.py` -> `data/toy_phonons.npz`; `dn_phonons.py MU [NMAX] [--mapped]` -> `data/dn_phonons_muMU*.npz`) |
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

| `test_dn_model.py` | DN series vs exact harmonic trace; traction vs Rayleigh collocation; flat dispersion; Hessian/mobility symmetry; 1D Bragg gap and K-point Dirac levels from the full linearisation vs the O(R) theory; static hexagon near onset (Goldstone, (I-6)); all of these also for the mapped DN backend, plus its exact harmonic trace at k_c zeta_max = 1.3, its linearisation = finite difference of the discrete operator, and translation equivariance on the oversampled grid |

## Solver structure

A model supplies `L(k)`, `mobility(k)`, and the pointwise nonlinear gradient/curvature;
`HexSolver` finds C6v-symmetric static states (Newton on one amplitude per orbit, mass
conserved, inversion fixes the translation gauge) and continues them in eps through
folds (pseudo-arclength); `bloch_eigs` diagonalises D^{1/2} U''(q) D^{1/2}. The DN model
model (`dn.py`) supplies the non-local versions: the Craig-Sulem DN operator, finite-mu
magnetostatics through [mu G(zeta) + G(-zeta)] xi = (H_i - H_o) G(-zeta) zeta, and U'' and
G(zeta0) on Bloch functions by forward-mode duals (value periodic, tangent at Bloch q).

Validity: the DN series converges for k_c R <~ 0.08 (k_c zeta_max <~ 0.55). For mu_r = 2 the
saddle node sits at k_c R ~ 0.09 and the stable branch lies beyond; mu_r = 1.3 and 1.5 have
their stable hexagons inside the range.

Large amplitudes: `DNModel(dn="mapped")` (`mapped.py`) solves Laplace's equation in the
sigma coordinate z = -H + (H + zeta)(s + 1)/2, Fourier-Galerkin on the cell basis times
Chebyshev collocation in s, with the exact decaying-field condition phi_z = |D| phi at the
flat bottom. Three things are needed for phonons on tall cones:
1. the linearisation is the exact derivative of the discrete operator (adjoint solve), not
   the continuum shape derivative, which differs from it by the truncation error;
2. the grid is oversampled (`HexCell(oversample=2.5)`), because the map coefficients
   1/a^2, grad zeta/a alias on the cubic-alias-free grid and break translation invariance;
3. `bloch_eigs` uses the direct form omega^2 = eig(G U'') (`form="direct"`, the default for
   the mapped model): G and U'' of the truncated problem are symmetric only up to the
   truncation edge, and symmetrising them lifts the Goldstone modes off zero.
With these the Goldstone pair sits at 1e-8 or below and the speeds converge spectrally.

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

## mu_r = 2 upper branch (mapped DN, `data/dn_phonons_mu2_mapped_*.npz`)

Fold eps_sn = -0.0304, k_c R_sn = 0.090. Stable hexagons, stress-free lattice, nmax 6
(k_c zeta_max approximate, from the nmax 4 branch at the same R;
cT0 = (I-3) at kp*, B1 prediction (I-6) = 9 beta (1 + eps) R):

| eps | kp*/kc | k_c R | k_c zeta_max | c_T / cT0 | c_L / c_T | pinned (kp = kc) c_T / 0.5 | omega^2 B1 / (I-6) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| -0.026 | 0.963 | 0.119 | 1.0 | 0.939 | 1.665 | 0.937 | 0.85 |
| -0.012 | 0.955 | 0.147 | 1.3 | 0.956 | 1.675 | 0.940 | 0.77 |
| 0.003 | 0.953 | 0.167 | 1.4 | 0.971 | 1.681 | 0.945 | 0.72 |
| 0.017 | 0.951 | 0.183 | 1.6 | 0.984 | 1.687 | 0.948 | 0.68 |
| 0.031 | 0.949 | 0.198 | 1.7 | 0.994 | 1.691 | 0.950 | 0.65 |
| 0.05 | 0.947 | 0.217 | 1.9 | 1.005 | 1.697 | 0.951 | 0.61 |
| 0.10 | 0.941 | 0.259 | 2.2 | 1.024 | 1.709 | 0.946 | 0.53 |
| 0.20 | 0.928 | 0.334 | 2.6 | 1.043 | 1.727 | 0.914 | 0.41 |

- Unlike mu_r <= 1.5, the stress-free lattice of the tall cones is dilated: kp* falls to
  0.95 kc at onset of the upper branch and 0.93 kc at eps = 0.2.
- c_T rises from 0.94 to 1.04 of (I-3) and c_L/c_T from 1.66 towards sqrt3; on a cell
  pinned at kc, c_T stays at 0.91-0.95 of 0.5 over the whole range.
- (I-6) (linear in R) fails on the upper branch: omega_B^2 is 0.85 -> 0.40 of it.
- At Gamma, A1 crosses E2 near eps = 0.1 (A1 0.296, E2 0.2975 at nmax 8).

Resolution (fixed kp, nmax 5/6/7/8, `data/dn_mapped_convergence_mu2.npz`): at eps = 0.2,
c_T/cT0 = 1.072/1.047/1.044/1.045, c_L/c_T = 1.706/1.727/1.730/1.731, omega^2_E2 changes by
1.5% from nmax 6 to 8; kp* moves by 0.3% from nmax 5 to 6. The cone tip (k_c zeta_max = 2.6
at eps = 0.2) slows the spectral convergence but does not stop it, so the boundary-integral
DN is not needed for mu_r = 2 up to eps = 0.2.

## mu_r = 3, 10: where the spectral solver stops (`data/dn_mapped_probe_mu3_mu10.npz`)

The cones of larger mu_r are narrow spikes (k_c zeta_max / k_c R ~ 12-20, against 8 for
mu_r = 2), and the Fourier resolution converges slowly or not at all:

- mu_r = 3: fold at eps_sn ~ -0.124, k_c R_sn ~ 0.12 (branch at nmax 6; not yet checked at
  higher nmax). On the upper branch at eps = -0.084, nmax 6/7/8 give k_c R = 0.1875/0.1807/0.1772
  and c_T/0.5 = -/0.876/0.868 (nmax 6 is unresolved: Goldstone at 1e-4). The error halves
  per nmax step, so nmax 8 leaves 1-2 %, and it grows with eps.
- mu_r = 10: the lower branch runs far subcritical. At eps = -0.11 it is converged
  (k_c R = 0.0402, k_c zeta_max = 0.44); at eps = -0.23 and -0.35 k_c R keeps falling with nmax
  (0.052 -> 0.038 over nmax 4-8 at eps = -0.23) while zeta_max stays fixed: the tip sharpens
  beyond the basis. At nmax 4 the branch runs to eps = -0.79 with k_c zeta_max = 13, an
  unresolved artefact.

These need a discretisation that resolves the tip locally (boundary integral with
adaptive panels), as planned for this case.

## Boundary-element DN (`rosensweig_ld.bem`, in progress)

For tip-dominated surfaces the DN operators are computed by collocation BEM on the surface
itself (`pip install -e .[bem]`: scipy, numba):

- `bem.green`: doubly periodic Laplace Green's function (Ewald; Bloch phase q), checked against
  the spectral sum to 1e-16; its smooth part G - 1/(4 pi r) is tabulated (h = 0.1, tricubic,
  error 5e-9) for fast assembly.
- `bem.mesh`: C6v-symmetric, periodic mesh of the WS hexagon from concentric hexagonal rings,
  radially graded towards the tip (rho_i = R_ws (i/n)^p), P2 densities, 12 n^2 nodes;
  O(h^4) nodal gradients and a degree-4 polynomial surface reconstruction per element
  (constrained to interpolate the element's nodes).
- `bem.assemble` / `bem.dn`: single/double-layer matrices (Duffy for self, adaptive
  subdivision for near elements), free terms from the constant solution (exact for
  constants), G(zeta) and G(-zeta) via the first-kind system with zero total flux.

Accuracy (exact harmonic traces exp(i G.x +- |G| z), |G| = kc): flat surface 3e-5 at n = 12;
the mu_r = 2 hexagon at eps = -0.02 (kc zeta_max = 1.1) 8.7e-4 / 3.1e-4 at n = 12 / 16, at
eps = 0.2 (kc zeta_max = 2.8) 3.9e-3 / 1.4e-3, i.e. about O(h^3.5). Assembly takes 10-20 s
for N <= 3072.

Statics and long-wave phonons on the mesh (`bem.static`, `scripts/bem_hexagons.py`):
magnetostatic transmission [mu G(zeta) + G(-zeta)] xi = (H_i - H_o) G(-zeta) zeta, traction
f = (mu - 1)/2 (mu H_n^2 + H_t^2), surface tension as the L2 projection of the P2 weak form,
C6v-reduced collocation, Newton-Krylov (finite-difference JVP, shape-derivative or
finite-difference Jacobian preconditioner) and pseudo-arclength continuation in eps at kp = kc.
Speeds from the long-wave elasticity of the relaxed lattice:
m c_T^2 = E_sh''/4 - kp E'/4, m c_L^2 = (kp^2 E'' + E_sh'')/4 - kp E'/2 (E energy per area
vs kp, E_sh under pure shear diag(1+e, 1-e), C2v-relaxed; m translation mass).

The surface tension must be the weak (Galerkin) form: patch-fit second-derivative stencils are
O(h^3) on smooth surfaces but saturate at the grid scale (largest eigenvalue ~10x below
(pi/h)^2 at the tip spacing), so tip-localised grid modes are under-stabilised against the
magnetic traction. With that stencil the mu_r = 3 continuation stalled near eps = -0.09 and the
shear stiffness came out negative; with the weak form both are regular.

mu_r = 2 (validation against the mapped DN): R = 0.12857 / 0.12826 / 0.12820 at n = 8 / 12 / 16
(eps = -0.02; mapped 0.1282) and 0.31915 / 0.31887 / 0.31882 (eps = 0.2; mapped 0.3190).
Speeds (n = 12 / 16): eps = -0.02, c_T 0.4703 / 0.4701, c_L 0.7593 / 0.7595;
eps = 0.2, c_T 0.4576 / 0.4588, c_L 0.7946 / 0.7957. The spectral Bloch speeds at q = 0.01
(nmax 6 / 7: c_T 0.4690 / 0.4693, c_L 0.7541 / 0.7577 at eps = -0.02; 0.4568 / 0.4573,
0.7879 / 0.7890 at eps = 0.2) are still moving with nmax, towards the BEM values; the residual
difference in c_L (~0.8 % at eps = 0.2) is within the Bloch truncation error at these heights.

mu_r = 3 (`data/bem_branch_mu3_n16_p1.4.npz`, `data/bem_speeds_mu3_n16_p1.4.npz`): one
saddle node at eps_sn = -0.1122, R_sn = 0.114 (mapped nmax 4 / 6: -0.129 / -0.124); the upper
branch continues without further folds to eps = 0.21 (R 0.393, kc zeta_max 3.9). Mesh check at
eps = -0.091: R = 0.1616 (n 16, p 1.4) vs 0.1607 (n 20, p 2.0). Upper-branch speeds (n 16; the
n 20 values, `data/bem_speeds_mu3_n20_p1.4.npz`, differ by <= 0.15 %):

| eps | R | c_T | c_L |
|---|---|---|---|
| -0.0995 | 0.1489 | 0.4175 | 0.5962 |
| -0.0029 | 0.2451 | 0.4524 | 0.7484 |
| 0.2044 | 0.3871 | 0.4485 | 0.7717 |

mu_r = 10 (`data/bem_branch_mu10_*.npz`, `data/bem_speeds_mu10.npz`): the lower (unstable)
branch from the onset (n 16, p 1.6) shows R first decreasing (0.042 at eps -0.14 to 0.030 at
-0.26) while the peak sharpens (kc zeta_max 0.44 -> 0.96), then growing again. Near the saddle
node the tip is nearly conical (radius of curvature ~0.02 / kc, flank slope ~2.8), so the state
is transferred (P2 interpolation, `bem.mesh.interpolate`) to meshes graded towards the tip:
n 20, p 2.2 through the saddle node at **eps_sn = -0.4558, R_sn = 0.084** (kc zeta_max 2.8), and
n 20, p 2.6 for the upper branch from eps = -0.18 to 0.21 (R 0.617, kc zeta_max 11.3; tip radius
~0.009 / kc, resolved by ~10 rings). Mesh check at eps = -0.357: R = 0.207745 / 0.207691 /
0.207721 for (n, p) = (16, 2.2) / (20, 2.2) / (24, 2.4). The mapped nmax-4 branch misses all
of this (R monotonic, no fold above eps = -0.31).

Upper-branch speeds (`data/bem_speeds_mu10_hf.npz`), from Hellmann-Feynman stresses
(`long_wave_speeds(..., method="hf")`, see below):

| eps | R | c_T | c_L | E_sh'' | mesh |
|---|---|---|---|---|---|
| -0.400 | 0.168 | 0.356 | 0.279 | 0.147 | (20, 2.2) |
| -0.302 | 0.253 | 0.374 | 0.519 | 0.254 | (16 / 20 / 24, 2.2) |
| -0.201 | 0.330 | 0.375 | 0.569 | 0.364 | (20, 2.2) |
| -0.101 | 0.403 | 0.365 | 0.576 | 0.473 | (20, 2.6) |
| 0.002 | 0.474 | 0.353 | 0.566 | 0.586 | (20, 2.6) |
| 0.200 | 0.609 | 0.325 | 0.521 | 0.807 | (20, 2.6) |

c_T stays near 0.35-0.37 along the whole upper branch; near the fold c_L < c_T because the
lattice at kp = kc is far from its preferred spacing (E' large). Mesh checks of E_sh'':
0.25486 / 0.25483 / 0.25430 for n = 16 / 20 / 24 (p 2.2) at eps = -0.302, and 0.80710 / 0.80799
for (20, 2.6) / (24, 2.4) at eps = 0.200.

Why not energy differences. c_T^2 = (E_sh'' - kp E')/(4m) is a difference of nearly equal terms
(strong pre-stress at kp = kc), and E_sh'' taken as the second difference of the energies of
solved sheared states does not converge: at eps = -0.302 it is 0.249 / 0.228 / 0.222 for
n = 16 / 20 / 24 (the earlier "0.215 +- 0.005" extrapolated this drift), and at eps = 0.2 it is
1.09 / 0.39 for (20, 2.6) / (24, 2.4). The reason is that the discrete energy (the path integral
of the collocation residual) is not the exact potential of the discrete residual: for a tip
perturbation v at eps = 0.2, dU/du.v - <g, v> is ~1.5 % of |g||v|, so the energy of a solved
state carries an error first order in the shape change. The Hellmann-Feynman route takes the
stress sigma = dL/d(strain) at fixed nodal shape (L = U + lambda V, central difference in the
strain, eta = 0.002, affine mesh map) and differences sigma once between the solved +-de states;
the shape error then enters only at second order. Same method on mu_r = 2 (eps = -0.02) gives
c_T = 0.4693 / 0.4695, c_L = 0.7592 / 0.7593 (n 12 / 16), and on mu_r = 3 (eps = 0.204, n 16)
E_sh'' = 0.3555 against 0.3549 from energies, so the earlier mu_r = 2, 3 tables stand (there the
energy method was converged). E' and E'' agree between the two methods to ~1 % everywhere; only
E_sh'' differed. A mesh map that leaves a core round the tip undeformed (`deformed(..., core=...)`)
was tried and is not used (6 % off at mu_r = 3). The old energy-method speeds in
`data/bem_speeds_mu10.npz` are superseded.
Two numerical points this needed: the finite-difference JVP step must be small
(1e-8 (1 + |x|)), because the residual is strongly nonlinear on the grid scale at sharp tips
(with 1e-6 GMRES returned wrong directions and Newton stalled); and the sheared states start from
a predictor that keeps the peak round. The shear reference energy is taken in the same
C2v-reduced discretisation (offset vs C6v: 0.1-1 % of E_sh'').

## Next

Bloch (finite q) on the BEM mesh, finite depth (I-4), viscosity (I-5), and the C3v sector for
Theta != 0 (paper II).
