# Paper I: claims, figure captions (draft), and number map

Draft of 2026-12-18. Units: lengths 1/k_c, speeds (g sigma/rho)^(1/4), frequencies sqrt(g k_c).
R is the first-shell amplitude, zeta_0 = sum_j 2R cos(k_j.x) + ...; beta = (mu_r - 1)/(mu_r + 1);
eps is the reduced field (critical field at eps = 0).

## Claims

| # | Claim | Grade | Figure |
|---|---|---|---|
| C1 | The spike lattice is a 2D crystal: six low pattern modes per wave vector, at Gamma A1 + E2 + E1 + B1; E1 is the pair of acoustic phonons | proved (C6v characters), numerically checked | Fig. 1, Fig. 3 |
| C2 | The sound speeds are set by the flat-surface spectrum, c_T = (1/2)(g sigma/rho)^(1/4), c_L = sqrt(3) c_T, independent of amplitude, field and mu_r at leading order; nonlinear hexagons stay within 10 % (c_T) and 12 % (c_L) of it on the stress-free lattice away from the saddle node; towards the saddle node the longitudinal speed softens (mu_r = 3: c_L from 0.75 to 0.13 on the pinned lattice) | proved (weakly nonlinear), numerically checked | Fig. 2 |
| C3 | The nonlinear crystal has the predicted band layout; the acoustic branches leave Gamma with those slopes | numerically checked | Fig. 3 |
| C4 | Hexagons are subcritical; the breathing mode A1 softens towards the saddle node; the triad-phase mode B1 follows 9 beta (1 + eps) g k_c^2 R only at small amplitude | numerically checked (exponent 1/2 of A1: toy model only) | Fig. 4 |
| C5 | Viscosity turns the phonons diffusive below Q_c = 0.7625, Q = c q/(nu k_c^2), through one universal equation | proved within the reduction, numerically checked (toy model) | Fig. 5 |
| C6 | Inertia is phase inertia (m ~ R^2), not the cones' material mass (~R): a particle picture gives c ~ R^(1/2) | proved (leading order), numerically checked (toy model) | dashed line in Fig. 2 |
| C7 | Ridge patterns are 2D smectics: c^2 = sigma k_c/rho across, omega^2 = q^4/(4 k_c) along | proved (leading order), numerically checked (toy model) | none yet |
| C8 | In a layer of finite depth the sound speed becomes field dependent, (I-4) | formula only, not computed | none |

## Captions

**Fig. 1** (`fig1_modes.pdf`, double column). The Rosensweig spike lattice is a two-dimensional
crystal whose pattern modes are classified by C6v. (a) Static surface zeta_0 with the lattice
vectors a_1, a_2 and the Wigner-Seitz cell; bar: critical wavelength. (b) Reciprocal space: the six
critical wave vectors +-k_j on the circle |k| = k_c, the first Brillouin zone, and the path
Gamma-M-K-Gamma of Fig. 3. (c)-(f) The Gamma-point modes built from the six first-shell
amplitudes: A1 and E2 change their moduli, E1 and B1 their phases. E1 is a rigid translation and
continues into the two acoustic phonons. Leading-order shapes; each map is normalized to its
maximum, white is zero.

**Fig. 2** (`fig2_sound_speed.pdf`, single column, two panels; revised 2026-12-21). (a) Away from
the saddle node the sound speeds stay close to the leading-order values c_T = 1/2 and
c_L = sqrt(3)/2 (solid lines) while the pattern amplitude varies nearly tenfold; towards the saddle
node the longitudinal speed softens. Symbols: nonlinear static hexagons for mu_r = 1.3-3 (colors)
between the saddle node and eps = 0.2. Circles: spectral solver; squares: collocation cell solver
at eps = 0; triangles: boundary elements. Filled: stress-free lattice; open, joined by a line:
lattice pinned at k_c. Bars: change between the two highest resolutions, or difference between
elasticity and band slope (squares); the mu_r = 2 states with k_c R < 0.12 and the stress-free
mu_r = 3 states have no bars. Dashed: transverse speed if every spike carried its own material
mass. (b) Squared speeds for mu_r = 2 near the saddle node against 1/omega_A1^2; lines:
least-squares straight lines. The longitudinal speed follows the strain-amplitude formula; the
transverse speed does not depend on omega_A1. The text in `main.tex` is the current version.

**Fig. 3** (`fig3_bands.pdf`, single column). Six pattern bands lie below omega = 0.61: two acoustic
branches that leave Gamma with the slopes c_T and c_L (black lines, leading order at the lattice
wave number k* = 0.957) and four optical branches that end at Gamma in the levels A1, E2 (double)
and B1. Points: Bloch eigenfrequencies of the nonlinear crystal for mu_r = 2 at the critical field
(real-space cell solver, 24 x 24 grid, stress-free lattice, k_c R = 0.162), 15 wave vectors; thin
lines join the sorted eigenvalues and do not follow crossings. Dotted: long gravity wave of the
flat layer, omega^2 = q (1 - q)^2, which crosses the pattern bands. No error bars: deterministic
eigenvalues; the acoustic slopes differ by 1 % between the two directions.

**Fig. 4** (`fig4_optical_modes.pdf`, double column). Hexagons are subcritical, their breathing
mode softens towards the saddle node, and the triad-phase mode follows the leading-order
prediction only at small amplitude. Colors as in Fig. 2. (a) Branches k_c R(eps) on the lattice
pinned at k_c in weakly nonlinear scaling; dashed parts lie below the saddle node (dots). Black:
amplitude equation for beta -> 0. mu_r <= 2: spectral solver; mu_r = 3: boundary elements. (b) Squared
frequency of the A1 mode on the upper branch against the distance to the saddle node (stress-free
lattice). (c) Squared frequency of the B1 mode divided by 9 beta (1 + eps) g k_c^2 R; circles:
spectral solver, squares: real-space cell solver at eps = 0. Deterministic eigenvalues, no error bars.

**Fig. 5** (`fig5_viscous_crossover.pdf`, single column). Viscosity turns the phonons diffusive below
Q_c = 0.763 through one universal equation. Omega = omega/(nu k_c^2). (a) Decay rate and (b)
oscillation frequency. Lines: roots of Omega^2 + 4i Omega + 4[sqrt(1 - i Omega) - 1] = Q^2. Symbols:
complex Bloch eigenvalues of the conserved toy model with the flat-layer viscous impedance on every
plane wave (hexagon, k_c R = 0.033), 82 roots. Dashed: diffusion Q^2/2 and the inviscid Omega = Q;
dotted: Lamb's decay rate 2. Deterministic roots, no error bars; the median distance to the line is
4e-5.

**Fig. 6** (`fig6_fold_softening.pdf`, single column, appendix; proposed 2026-12-20). A soft breathing
mode softens only the longitudinal sound. Squared speeds omega^2/q^2 of the conserved toy model on
hexagonal lattices pinned at k_p = 1.01 (filled) and 1.02 (open), against the field above the
saddle node. Symbols: Bloch eigenvalues at q = 0.002. Lines: Eq. (strain-amplitude formula), no
adjusted parameter. The transverse speed stays finite; the longitudinal one falls and, at
k_p = 1.02, becomes imaginary below eps - eps_sn = 1.2e-4 (long-wave compression instability).
Deterministic eigenvalues, no error bars; largest distance to the line 0.03 (closest point to the fold).

**Fig. 7** (`fig7_ridge_dispersion.pdf`, single column, appendix). The ridge crystal is a
two-dimensional smectic: its phase mode is acoustic across the ridges and bends along them.
Symbols: Bloch eigenvalues of the stress-free ridge state of the conserved toy model (eps = 0.02,
k_p = 1.020, k_p R = 0.119). Lines: omega^2 = k_p q^2 and omega^2 = q^4/(4 k_p), no adjusted
parameter. Along the ridges, values with omega^2 < 1e-10 are not drawn (below the accuracy of the
eigenvalue).

## Number map (figure - file - text)

| Value | Data file / script | Figure | Text |
|---|---|---|---|
| c_T (stress-free) 0.451-0.502, i.e. 0.90-1.005 of 1/2 | dn_phonons_mu*.npz (cT), hex_bands_analysis_chi{0.5,1}_N24.json, hex_gamma_chi2.json (cT_elastic) | Fig. 2 | C2 "within 10 %" |
| c_L (stress-free) 0.766-0.867, i.e. 0.885-1.001 of sqrt(3)/2; c_L/c_T 1.665-1.727 | same | Fig. 2 | C2 "within 12 %" |
| amplitude range k_c R 0.036-0.334 (stress-free), to 0.387 (pinned) | same (R, R1) | Fig. 2 | caption "tenfold" |
| pinned mu_r = 3 (n = 16), eps -0.1110 ... 0.2044: c_T 0.405-0.457, c_L 0.127, 0.490, 0.596, 0.646, 0.678, 0.703, 0.737, 0.748, 0.769, 0.772 | bem_speeds_mu3_n16_p1.4.npz, bem_speed_scan_mu3.csv | Fig. 2 | caption, C2 |
| mesh check n = 12 against n = 16 (pinned, eps -0.1077, -0.0995, -0.0029): c_T within 0.0011, c_L within 0.0023 | bem_speed_scan_mu3.csv | Fig. 2 bars | caption |
| stress-free mu_r = 3 (BEM, n = 12): eps -0.0029: k* 0.891, c_T 0.458, c_L 0.807; eps -0.0746: k* 0.859, c_T 0.391, c_L 0.683 | bem_speed_scan_mu3.csv (lattice = free, kp_converged = 1) | Fig. 2 | not yet in C2 |
| mu_r = 2, eps = 0: k* 0.957, k_c R 0.162; band slopes 0.468/0.789 (Gamma-M), 0.474/0.780 (Gamma-K); lines 0.489/0.847 | hex_bands_chi1_N24.json, hex_bands_analysis_chi1_N24.json | Fig. 3 | caption |
| Gamma levels omega (omega^2): A1 0.405 (0.164), E2 0.532 (0.283), B1 0.600 (0.360) | hex_bands_chi1_N24.json | Fig. 3 | caption "below 0.61" |
| saddle nodes eps_sn -0.0026, -0.0070, -0.0304, -0.1122 (mu_r 1.3, 1.5, 2, 3); eps_sn/beta^2 -0.151, -0.175, -0.273, -0.449; beta -> 0: -0.136 | dn_phonons_mu*.npz, bem_branch_mu3_n16_p1.4.npz (eps_sn) | Fig. 4(a) | - |
| B1 ratio 1.01 (k_c R 0.036) to 0.41 (0.334) | dn_phonons_mu*.npz (w2_B1), cell-solver files | Fig. 4(c) | C4 |
| Q_c 0.7625; 82 roots, median deviation 4e-5, largest 5e-3 | data/toy_model/toy_viscous.csv | Fig. 5 | caption |
| a = 1.03 | notes/continuum_vs_particle.md (PR #5), particle_contrast.csv | Fig. 2 dashed | caption |

Cross-check between solvers at the same state: mu_r = 2 near eps = 0, spectral (eps = 0.0026)
c_T 0.4738, c_L 0.7967 against cell solver (eps = 0) 0.4724, 0.7995; mu_r = 1.5, spectral
(eps = -0.0022) 0.4933, 0.8443 against cell solver (eps = 0) 0.4882, 0.8406.
