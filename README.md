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
| `scripts/` | runs (`toy_phonons.py` -> `data/toy_phonons.npz`; `dn_phonons.py MU [NMAX] [--mapped]` -> `data/dn_phonons_muMU*.npz`; `bem_*.py` BEM branches, speeds and Bloch spectra; `depth_phonons.py`, `depth_hybrid.py`, `dn_viscous.py`, `kpoint_gap.py`, `kpoint_ring.py`) |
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
| `test_bem.py` | periodic Green's function, mesh, BEM DN vs exact traces, static hexagon vs DN, Bloch DN on flat and wavy surfaces, Bloch spectrum vs DN model |
| `test_finite_depth.py` | layer DN (series, mapped) vs exact layer harmonic, layer factor limits, flat dispersion, deep limit, static hexagon at h = 0.8 series = mapped |
| `test_c3v_sector.py` | C3v basis, unforced C3v = C6v, linear response of Theta to a C6v-breaking pressure |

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

## Boundary-element DN (`rosensweig_ld.bem`)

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


Bloch modes on the mesh (`bem.bloch.BEMBloch`, `scripts/bem_bloch.py`). The periodic part of
a mode exp(i q.x) v is solved with Bloch-phase kernels (single layer e^{-iq.d} G_q, double
layer e^{-iq.d} dG_q/dn; free terms from the q = 0 operator), the FE tension with d/dx -> d/dx
+ i q_x, and the continuum shape derivative of the traction. Checks: on a flat surface
omega^2 = k L(k) G0 to 1e-4; on the mu_r = 1.5 hexagon at eps = 0 (n 12, p 1.2) the lowest
omega^2 at q = 0.25, M and K agree with the DN model (nmax 6) to 1e-4 (K doublet split 5e-5),
imaginary parts ~1e-10; ~40 s per q at N = 1728 (`tests/test_bem.py::test_bloch_dn_*`).
The discrete problem is not translation invariant, so the Goldstone pair sits off zero by the
discretisation error; `BEMBloch.goldstone()` computes R = U''_0 t for the translations t once
per state and removes it with a rank-2 correction (both spectra are written).
mu_r = 3, eps = -0.003 (`data/bem_bloch_mu3_n16_p1.4_eps-0.003.npz`, N = 3072, ~2 min per q):

| q | omega^2 T / L (corrected) | uncorrected | c_T, c_L = omega/q |
|---|---|---|---|
| 0.02 Gamma-M | 0.00008 / 0.00022 | 0.0052 / 0.0053 | 0.452 / 0.748 |
| 0.05 | 0.00051 / 0.00138 | 0.0056 / 0.0064 | 0.451 / 0.743 |
| 0.1 | 0.0020 / 0.0053 | 0.0071 / 0.0101 | 0.446 / 0.731 |
| 0.25 | 0.0104 / 0.0271 | 0.0154 / 0.0304 | 0.408 / 0.659 |
| M | 0.0210 / 0.1226 | 0.0257 / 0.1265 | |
| K | 0.0789 / 0.0797 (+ 0.0450) | 0.0836 / 0.0837 | |

The small-q slopes reproduce the Hellmann-Feynman speeds of the same state (c_T 0.4524,
c_L 0.7484) to 0.03 %; on n 20 (N = 4800) c_T(q = 0.02) = 0.4522 and the Goldstone residual
|U''_0 t|/|t| halves (0.366 -> 0.181), i.e. it is discretisation error. The correction only
matters below q ~ 0.25 (at M and K it shifts omega^2 by 2-5 %, comparable to the remaining
mesh error there). n 20 needs ~14 GB for the dense complex q-operators, more than this machine
has (the run was killed after q = 0.02).
mu_r = 10 is not possible this way: on the upper-branch states (eps = -0.30, n 20 p 2.2; eps = 0.2,
n 20 p 2.6) the Goldstone residual is 133 and 281 (relative), concentrated on the nodes within
0.006 of the tip, and comes equally from the tension and traction linearisations. The
continuum shape derivative does not hold at that tip resolution (the static solve and the HF
stresses, which never linearise the shape, are unaffected). Needed: either the exact derivative
of the discrete operator (as for the mapped DN) or a much finer tip grading, with an iterative
(matrix-free) eigen-solver for the memory. With the Hessian now assembled in column blocks
(peak memory ~4 GB at N = 4800) the spectrum was computed: at eps = -0.30, q = 0.02 the
uncorrected U''(q) has negative eigenvalues of order -5e5 (n 20) and -1.7e6 (n 16), tip
modes, and the Goldstone residual falls only from 256 (n 16) to 133 (n 20), ~ h^3. The
Goldstone-corrected acoustic slopes, c_T = 0.347 / 0.351, c_L = 0.61 / 1.29 (n 20 / 16), are
therefore not usable (HF: 0.374 / 0.519). Refinement cannot close five orders of magnitude;
the route seemed to be the exact discrete derivative of the BEM quadrature with respect to the
node heights (`data/bem_bloch_mu10_n16_p2.2_eps-0.302.npz`). Tests of that route (n 20 p 2.2,
eps = -0.30) show it is not enough:
- The exact derivative of the discrete residual along t = Dx zeta0 (central difference of the
  full-mesh residual, `scripts/bem_goldstone_fd.py` -> `data/bem_goldstone_fd_mu10_*.json`)
  gives the Goldstone residual 85, against 133 from the continuum shape derivative. 98 % of it
  is on the nodes within 0.006 of the tip. The tension and traction parts are 268 and 237 and
  cancel only partly. The discrete problem with heights on fixed nodes is itself not
  translation invariant at this tip; the linearisation is not the cause.
- Stronger tip grading does not help: at p 3.0 (nearest node 2.6e-4 from the tip, against
  2.9e-3) the exact residual is 119; at p 3.6 the static state does not converge from the
  transferred one.
- The continuum tangent does produce the large negative tip modes. On the 12 C6v orbits within
  0.05 of the tip it differs from the exact Jacobian by 3.6 %, and the tip block has the
  eigenvalue -1602 instead of +243. Replacing it on the 169 tip columns (r < 0.1; FD of the
  full-mesh residual for one node per orbit, expanded by C6v, Bloch-phased; the difference is
  localised in rows within r < 0.3) removes all negative non-acoustic omega^2 at q = 0.02
  (lowest 0.019, 0.198).
- The acoustic branch is still wrong with that hybrid Hessian and the rank-2 Goldstone
  correction: c_T 0.345, c_L 0.302 at q = 0.02 and 0.344 / 0.114 at q = 0.05 (HF 0.374 /
  0.519); omega^2 < 0 at M and K. An error of 85 in U'' t enters at O(q) at finite q.
- Correcting the translation vectors on the tip nodes to minimise |U''_0 t| lowers the residual
  to 3.9 (r < 0.05), 2.5 (0.1) and 1.5 (0.2), changing t by 1-5 %. That is still above the
  0.37 with which the correction works at mu_r = 3.
Node-motion (ALE) acoustic dofs (`bem.ale`, `scripts/bem_bloch_ale.py`, development runs in
`data/bem_ale_mu10_scan.json`):
- A rigid shift of all nodes (heights carried) changes the discrete residual by 1e-4 relative
  (heights: 85): the translation is an exact null vector in node coordinates.
- The acoustic part of a Bloch mode is carried by a node shift phi(r) (1 + i q.x) e_k near the
  tip (rigid for r < r1, C2 step to zero at r2) and by heights elsewhere. The node-motion
  responses are exact (FD of the full-mesh residual, 2 x 6 assemblies). The node displacement
  must be P1 at the midside nodes, because the FE operators assume straight-sided elements
  (with smooth midside motion the tension response was off by 7.6). The direct form
  G U''_ALE uses U''_ALE = H (1 - T P) - K P. A Galerkin form with the rows replaced by
  symmetry fails: W H is far from Hermitian at the grid scale (FE consistent vs lumped mass).
- mu_r = 3 (check): the node-motion Goldstone residual K(0) is 0.26; with K(0) subtracted,
  c_T, c_L = 0.4486, 0.7496 at q = 0.02 (HF 0.4524, 0.7484; height form 0.452, 0.748), and
  0.406 / 0.654 at q = 0.25 (height form 0.408 / 0.659).
- mu_r = 10: K(0) is 0.83 (r 0.1-0.6), 100 times below the height form. The negative tip modes
  of the continuum tangent still need the exact tip columns. With both, all omega^2 at M and K
  are positive (K doublet split 1.6 %). The acoustic speeds, however, depend on the cutoff and
  on the extent of the exact tip columns:

  | r1-r2 | tip columns / rows | K(0) | c_T, c_L at q = 0.02 |
  |---|---|---|---|
  | 0.1-0.6 | r < 0.1 / r < 0.3 | 0.83 | 0.258, omega_L^2 < 0 |
  | 0.1-0.6 | none | 0.83 | 0.308, 0.624 (negative tip modes return) |
  | 0.2-1.0 | r < 0.1 / r < 0.3 | 0.40 | 0.179, omega_L^2 < 0 (0.177, 0.521 at q = 0.05) |
  | 0.02-0.1 | r < 0.1 / all | 5.2 | 0.315, 0.685 |

  HF: 0.374, 0.519. The scatter of +-30 % came from the region where node motion (exact
  discrete) and heights (continuum tangent plus a partial exact patch) meet: the internal
  relaxation of the tip under a long-wave strain runs through the height Hessian there, which
  was not consistent with the exact one to the 1e-4 level the acoustic omega^2 needs.
Node-coordinate tip (`bem.ale.tip_node_correction`, `scripts/bem_bloch_ale.py --tip RC`; results
in `data/bem_bloch_ale_*.npz`, `data/bem_ale_mu10_scan.json`):
- Within RC of the tip the perturbation dofs are node coordinates: vertex nodes move along the
  static normal (the midsides of their edges follow horizontally, P1), midside nodes move
  vertically. All their columns are exact (FD of the full-mesh residual, one node per C6v orbit:
  42 orbits for RC = 0.25 at mu_r = 10, about 45 min on 4 cores). They enter the height-space
  operator as H(q) + D_q EE^-1, EE the map from these dofs to Eulerian nodal heights.
- The ALE response is written in a localised form: node response minus the Hessian of its
  Eulerian equivalent (-phi t), which vanishes beyond r ~ 1 (1e-8), Bloch-summed by the phase
  alone; the remainder of the mode is the phased translation exp(-i q.x) t. The projection P is
  on the phased translation too. Without the phase the acoustic subspace is not covariant under
  the little group of K and the K doublet splits (1.6 % at mu_r = 3; at mu_r = 10 omega^2 0.036 and 0.056).
- With K(0) subtracted, the zeroth-order node response cancels from U''_ALE; what remains is the
  exact tip columns, the phased projection and the first-order (i q.x) node response.
- mu_r = 3 (RC 0.4, r 0.1-0.35): c_T, c_L = 0.4517, 0.7515 at q = 0.02 and 0.4446 / 0.7341 at
  0.1 (HF 0.4524, 0.7484). The K doublet is split by 0.2 %; omega^2 at M 0.0207, 0.0526, 0.122.
- mu_r = 10 (RC 0.25):

  | q | c_T | c_L | lowest omega^2 |
  |---|---|---|---|
  | (0.02, 0), r 0.05-0.2 | 0.3914 | 0.5206 | |
  | (0.02, 0), r 0.02-0.1 * | 0.3914 | 0.5233 | |
  | (0.03, 0.03) * | 0.3915 | 0.4746 | |
  | (0.05, 0) | 0.3901 | 0.4611 | |
  | (0.1, 0) * | 0.3852 | 0.3983 | |
  | M (0.5, 0) | | | -0.0012, 0.0154, 0.110 |
  | K (0.5, 0.289) | | | -0.0067, 0.0677, 0.0682 |

  Rows without * from `scripts/bem_bloch_ale.py`; rows with * from the development script,
  which also drops the tip-correction rows beyond r = 2 (r 0.05-0.2 there: 0.3914 / 0.5233 at
  q = 0.02, so that truncation moves c_L by 0.5 %). HF: 0.374, 0.519. The cutoff dependence is
  gone (four digits). c_L at q -> 0 agrees with HF to 1 %, c_T is 4.6 % above it. c_L drops quickly with q because the longitudinal branch
  repels the low breathing branch (omega^2 0.019 at q = 0.02, 0.075 at q = 0.1).
- RC check (development script; 42 / 55 / 76 orbits for RC = 0.25 / 0.35 / 0.5, each further
  shell about 20-40 min of FD on 4 cores):

  | RC | c_T, c_L at q = 0.02 | lowest omega^2 at M | at K (singlet; doublet) |
  |---|---|---|---|
  | 0.25 | 0.3914, 0.5233 | -0.0012 | -0.0065; 0.0677, 0.0682 |
  | 0.35 | 0.3857, 0.5526 | +0.0038 | -0.0014; 0.0655, 0.0661 |
  | 0.5 | 0.3780, 0.5793 | +0.0108 | +0.0056; 0.0625, 0.0632 |

  HF: 0.374, 0.519. At RC = 0.5 all omega^2 at M and K are positive: the negative mode was a
  tip-discretisation error, not a soft mode of the state. c_T converges towards HF (+1 % at
  RC 0.5). c_L does not converge: it rises by about 0.03 per 0.1 in RC and is 12 % above HF at
  RC 0.5; the low M/K singlet is not converged either. The exact/continuum boundary moves out
  with RC, and the rows of the continuum columns just outside it stay inexact near the tip; the
  longitudinal (compressional) response is the one that runs through the tip relaxation most.
  Status: mu_r = 10 BEM Bloch gives c_T to ~1 %, all zone-boundary omega^2 positive, but c_L is
  not yet reliable (HF stays the reference).

## Finite depth (I-4) (`DNModel(..., depth=h, mu_b=1)`, `scripts/depth_phonons.py`)

Layer of depth h on a non-magnetic bottom (mu_b = 1): L(k) = 1 + k^2 - H^2 M(k) with the layer
factor T = (tanh kh + r)/(1 + r tanh kh), r = mu_b/mu in the magnetic lower region and r = 0
(rigid bottom) for the mobility G0 = k tanh kh; the DN series multiplies the odd orders by T,
and the mapped DN gets the Robin row phi_z = r |D| phi at z = -h. Tests
(`tests/test_finite_depth.py`): layer DN vs the exact layer harmonic, flat dispersion, deep
limit, static hexagon series = mapped. mu_r = 1.5, mapped DN, nmax 4 (stress-free c_T vs
(I-3) c_T^2 = L''(kp) G0(kp)/8 at kp*):

| h | k_c | eps_sn | eps | c_T (pred) | c_L/c_T | pinned c_T |
|---|---|---|---|---|---|---|
| inf | 1 | -0.0070 | 0 / 0.1 | 0.4932 (0.4988) / 0.4934 (0.4933) | 1.710 / 1.720 | 0.4931 / 0.4760 |
| 2 | 1.0114 | -0.0073 | 0 / 0.1 | 0.4948 (0.4981) / 0.5001 (0.4930) | 1.690 / 1.619 | 0.4950 / 0.4849 |
| 0.7 | 1.0587 | -0.0116 | 0 / 0.05 | 0.4057 (0.3959) / 0.4096 (0.3911) | 1.544 / 1.377 | 0.4094 / 0.4105 |
| 0.5 | 1.0661 | -0.0147 | -0.01 / 0.02 | 0.3507 (0.3433) / 0.3503 (0.3384) | 1.496 / 1.329 | 0.3559 / 0.3543 |

- The depth lowers c_T through G0 = k tanh kh, and (I-3) at kp* captures it to 1-5 % (the
  residual grows as the layer gets shallower and with eps).
- Along the branch c_T changes by < 1 % at every depth: field independence survives finite
  depth at the level of the nonlinear corrections (linear theory: d ln c_T/d eps = -0.03 at
  h = 0.5, changing sign near h = 1).
- c_L/c_T falls below sqrt3 and decreases with field. A likely reason: at finite depth the
  small-q Bloch spectrum has a third acoustic branch, longitudinal like the L phonon, with
  speed 0.78 at h = 0.5 and 1.43 at h = 2, close to the shallow-water speed sqrt(g h) = 0.71,
  1.41 (absent at h = inf, where the long gravity wave is not acoustic). Its repulsion of the
  L branch would lower c_L; not yet checked quantitatively.
- Resolution: nmax 5 at h = 0.7 gives c_T = 0.40577 / 0.40960 (eps 0 / 0.05) against
  0.4057 / 0.4096 at nmax 4 (`data/depth_phonons_mu1.5_h0.7_n5.npz`).

## Viscosity (I-5) on the DN states (`rosensweig_ld.viscous`, `scripts/dn_viscous.py`)

Flat-surface impedance Z(k, omega) = (rho/k)[(2 nu k^2 - i omega)^2 - 4 nu^2 k^4
sqrt(1 - i omega/(nu k^2))] in the Bloch problem rho omega^2 h = G[U'' + Delta Z(omega)] h,
Delta Z = Z + rho omega^2/k applied per reciprocal vector |q + G| (linear viscous layer under
the curved surface: the boundary-layer correction is O(R)). The phonon root at q = 0.01 along
Gamma-M is followed as nu varies (nu = c q/Q), against the universal
law Omega^2 + 4i Omega + 4[sqrt(1 - i Omega) - 1] = Q^2 (Q_c = 0.7625), and against the
one-mode projection -m omega^2 + sum_G |t_G|^2 Delta Z(|q + G|, omega) + m c^2 q^2 = 0 with the
curved-state mass m = t^H G^-1 t of the translation mode t:

| state | k_c R | median / max |Omega - universal| | median / max |Omega - projection| |
|---|---|---|---|
| mu 1.5, eps -0.0065 (series) | 0.055 | 0.005 / 0.013 | 2e-4 / 8e-4 |
| mu 1.5, eps 0 (series) | 0.085 | 0.016 / 0.032 | 2e-3 / 0.035 |
| mu 2, eps 0.1 (mapped) | 0.256 | 0.15 / 0.60 | 2e-4 / 0.030 |

- Near onset the universal law holds to O(R) (1.5 % extra damping at k_c R = 0.085).
- On the tall cones it fails: at mu 2, eps 0.1 the slow (diffusive) root is 0.66 of the
  universal one, the two overdamped roots below Q_c merge into one at Omega = -0.18 i (Q = 0.7),
  and at Q = 6 Omega = 5.13 - 1.86 i against 5.48 - 1.37 i.
- The one-mode projection reproduces the full Bloch roots to 1e-3 (worst 3e-2 at the fast
  overdamped root at Q = 0.1): the viscous crossover of the lattice phonon is set by the mass
  m and the spectral weights |t_G|^2 of the translation mode on the curved state, i.e. by the
  static shape alone.

## C3v sector (Theta != 0) (`HexSolver(..., sector="C3v")`, `static.Forced`, `static.theta`)

The static solver can run in the C3v-invariant subspace (one complex amplitude per C3v orbit
pair, real where -O = O), where the triad phase Theta (sum of the first-star phases) is free.
An external pressure p (`Forced(model, p)`) that breaks C6v sets Theta != 0. Tests
(`tests/test_c3v_sector.py`): the basis spans all C3v fields; unforced C3v = C6v state; linear
response Theta = 3 h kp/(R omega_B^2) to 0.02 % (toy) and 0.4 / 1.8 % (DN at k_c R = 0.004 /
0.021). This is the input for paper II (K-point gap 2 sqrt3 t sin(Theta/3)).

## K-point Dirac mass beyond leading order (`scripts/kpoint_gap.py`, `scripts/kpoint_ring.py`)

Forced C3v states (B pressure on the first star, `static.Forced`) of the DN model give Theta != 0;
the Dirac triplet at K is picked by its weight on the plane waves |K + G| = kp/sqrt3. Note: the
lowest levels at K belong to the 2 kappa shell (|K + G| = 2 kp/sqrt3 = 1.155 kp, close to k_c),
not to the Dirac triplet.

The three-wave result gap = 2 sqrt3 t sin(Theta/3), with t fixed by the Theta = 0 splitting
(3t), fails already at small R. The triplet is a three-site ring whose bond has two parts: the
direct coupling t ~ R through c_k = R e^{i theta_k} and a second-order coupling s ~ R^2 through
the 2 kappa shell, which uses c_{-i} c_{-j} = R^2 e^{i theta_k} e^{-i Theta}. With
tau = t + s e^{-i Theta} the levels are d - 2|tau| cos((Theta + 3 arg tau + 2 pi n)/3), so

    splitting at Theta = 0:  3 (t + s),      small-Theta gap:  2 sqrt3 (t - 2 s) sin(Theta/3).

s < 0, so the Dirac mass exceeds the splitting-based estimate by (t - 2s)/(t + s) = 1 + 3|s|/t.
Lower-branch hexagons (`data/kpoint_ring_mu*.npz`; t, s from the splitting and the gap of a
weakly forced state):

| mu_r | t/R (DN; O(R) theory) | s/R^2 (DN; O(R) Bloch matrix) | (t - 2s)/(t + s) at k_c R = 0.002 / 0.01 / 0.02 |
|---|---|---|---|
| 1.5 | 0.2407; 0.2407 | -2.45; -2.16 | 1.05 (R 0.0017) / 1.41 (0.011) / 1.94 (0.021) |
| 2 | 0.3412; 0.3416 | -5.68; -5.45 | 1.10 / 1.69 / 3.25 |
| 3 | 0.4645; 0.4677 | -11.9; -11.8 | 1.22 (R 0.0026) / 3.02 (0.012) / 10.0 (0.024) |

- t agrees with the O(R) coupling (t_K_prediction) to 0.1 % at the smallest R; s/R^2 is
  constant at small R and is reproduced by the same extraction on the O(R) Bloch matrix to
  1-12 %: it is second-order perturbation theory in the O(R) problem, not a new vertex.
- Near the fold of the lower branch t + s nearly cancels (the singlet-doublet splitting almost
  closes) while t - 2s keeps growing: the ratio reaches 13 at mu 2, eps -0.02.
- The ring model with t ~ R and s ~ R^2 rescaled by R(Theta)/R(0) reproduces the gap over the
  whole forced range: to 1-3 % up to Theta = 0.86 on the mu 1.5 upper-branch state
  (k_c R = 0.084, nmax 4 and 6 identical to 1e-5) and on lower-branch states, 7 % at
  Theta = 0.87 for mu 2 (mapped, k_c R = 0.133, where the doublet mixes with the 2 kappa
  doublet: shell weights 0.43). Against the t-only formula the gap is 1.69 / 1.67 times
  larger at small Theta on these two upper-branch states.
- `data/kpoint_gap_mu2_eps-0.0196087_n4_mapped.npz`: the forced branch ends at Theta = 1.09
  (fold in the pressure); the rows from h = 0.25 on are a different (down-hexagon) state.

For paper II: the leading-order Dirac mass 2 sqrt3 t sin(Theta/3) carries a correction factor
1 + 3|s|/t = 1 + c R with c = 31 (mu 1.5), 50 (mu 2), 77 (mu 3) per unit k_c R at small R,
relative to the splitting at Theta = 0, and 1 + 2|s|/t (88-100 beta k_c R) relative to Eq. (t).
The bond s is the path through the 2 kappa triplet (~90 %) plus the direct G1 W term
(`scripts/kpoint_second_order.py`). The nonlinear masses of paper II are reproduced by this
solver: 0.0559 (chi 0.5) and 0.157 (chi 1, mapped nmax 5) per unit Theta, against 0.0565 and
0.155. Write-up and proposed manuscript text: `docs/paper2_dirac_mass.md`.

## Finite depth: the longitudinal phonon and the shallow-water wave (`scripts/depth_hybrid.py`)

Small-q Bloch spectrum on pinned upper-branch states (mapped DN, nmax 4, q = 0.01 along
Gamma-M) and Rayleigh-Ritz problems on v_L = d zeta0/dx, v_0 = the G = 0 plane wave (mean
level) and v_A = zeta0 (amplitude):

| state | c_T | sqrt3 c_T | v_L alone | {v_L, v_0} | {v_L, v_0, v_A} | full c_L | full c_sw (sqrt(g h)) |
|---|---|---|---|---|---|---|---|
| mu 1.5, h 0.5, eps 0.01 | 0.356 | 0.616 | 0.619 | 0.537 | 0.510 | 0.476 | 0.781 (0.707) |
| mu 1.5, h 0.7, eps 0.05 | 0.411 | 0.711 | 0.713 | 0.623 | | 0.558 | 0.923 (0.837) |
| mu 2, h 0.7, eps 0 | 0.415 | 0.719 | 0.793 | 0.660 | 0.617 | 0.528 | 0.923 (0.837) |
| mu 1.5, h 2, eps 0.1 | 0.485 | 0.840 | 0.924 | 0.901 | 0.855 | 0.785 | 1.428 (1.414) |

- In shallow layers the longitudinal translation alone has the speed sqrt3 c_T (0.3 % at
  mu 1.5, h 0.5 and 0.7); its coupling to the mean-level wave lowers c_L and raises c_sw above
  sqrt(g h) (level repulsion). The three trial vectors capture 75 % (mu 1.5, h 0.5) and 54 %
  (mu 2, h 0.7) of the drop of c_L below sqrt3 c_T; the rest needs a dressed mean-level mode.
- At h = 2 the mean-level coupling is weak (0.92 -> 0.90), and v_L alone already lies 10 %
  above sqrt3 c_T: there the departure from sqrt3 is not this mechanism.
- mu 2 at h = 0.7 behaves like mu 1.5 (c_L/c_T = 1.27).

## Next

- BEM Bloch at mu_r = 10: with node-coordinate exact tip columns (RC 0.5) c_T is within 1 % of
  HF and all omega^2 at M and K are positive; c_L still drifts with RC (0.523 / 0.553 / 0.579
  for RC 0.25 / 0.35 / 0.5, HF 0.519). Next, if needed: exact rows as well (adjoint or row FD)
  or the (24, 2.2) mesh.
- Paper I: apply `docs/paper1_revision_proposal.md` in the paper I thread (mu_r = 10, finite depth,
  viscosity on nonlinear states, Bloch checks).
- Paper II: apply `docs/paper2_revision_proposal.md` in the paper II thread.
- Finite depth: a dressed mean-level mode for the remaining c_L shift; deep-layer limit of the
  mapped DN with a bottom (h -> inf fails numerically at h = 1e9).
