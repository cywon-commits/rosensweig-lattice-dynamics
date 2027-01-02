# Paper I: W1 (story) and W2 (figures, section outline)

W1 and W2 confirmed by the author on 2026-12-20 (key sentence, journal, Sec. VII in the main
text, N1-N4 first). Writing guide: W1-W8. Units and symbols as in `figure_captions.md`.

## W1. Key sentence (confirmed 2026-12-20)

We show that the acoustic phonons of the Rosensweig spike crystal are phase modes whose stiffness
and inertia both scale with the squared pattern amplitude, so that the sound speeds are fixed by
the flat-surface spectrum alone. Nonlinear calculations find them within about 10% of these
values over a tenfold range of amplitude, away from the saddle node.

Sentence 1 is proved at leading order (verb "show"); sentence 2 is numerically checked (verb
"find"). The softening near the saddle node is not part of the key sentence; it is treated in
Sec. VI with the verb its evidence allows (see N1-N3). Rejected: K2 (viscosity in the key
sentence), K3 (symmetry first).

Confirmed with it: Physical Review E, Regular Article; viscous damping stays in the main text as
Sec. VII; N1-N4 are run before W3.

Status 2026-12-23: complete draft, REVTeX build `manuscript/main.pdf` (13 pages); consistency, figure and style checks done (see CHANGES.md).
Status 2026-12-21: stage W3 drafted in `manuscript/main.tex` (Secs. II-VII, Tables I-II); the three
proposals (C5 split, Fig. 6 as the test of the strain-amplitude formula with Table III for the
leading-order check, Fig. 2 extended with panel (b)) are confirmed. See `manuscript/CHANGES.md`.

## W1. Claims, grades, robustness, place

| # | Claim | Grade | Robustness | Place |
|---|---|---|---|---|
| C1 | Six pattern modes per wave vector; at Gamma A1 + E2 + E1 + B1; E1 = two acoustic phonons | proved | C6v characters; confirmed by two nonlinear solvers | Sec. II, Fig. 1 |
| C2a | lambda = mu = (3/8) L''(k) k^2 R^2 (structure known for dissipative hexagons; mu = (1/4) sigma x excess area is the mechanism of Domino et al. for the Faraday lattice; new here: both constants from the energy, no magnetic contribution at this order), m = 3 rho k^2 R^2/G0(k) (new: phase inertia), hence c_T^2 = L'' G0/(8 rho), c_L = sqrt(3) c_T | proved (leading order) | toy model to 2e-4; mu and m separately | Sec. III, Eqs. (9)-(13) |
| C2b | Nonlinear hexagons: c_T within 8 %, c_L within 12 % of C2a on the stress-free lattice, mu_r <= 2 with eps - eps_sn >= 0.004 up to eps = 0.2, and mu_r = 3 at eps = 0; k_c R = 0.036-0.33 | numerically checked | three solvers; cross-check 0.3-1 %; the cell-solver state of mu_r = 3 is excluded (translation mode not converged) | Sec. V, Fig. 2(a), Table II |
| C3 | Band layout of the nonlinear crystal as predicted; acoustic slopes agree with elasticity/inertia to 1 % (T) and 3 % (L) | numerically checked | one solver, shown for mu_r = 2 at eps = 0 | Sec. V, Fig. 3 |
| C4 | Subcritical branches; A1 softens towards the saddle node; B1 follows 9 beta (1 + eps) g k_c^2 R only at small amplitude | numerically checked | two solvers for B1; A1 exponent 1/2 toy model only | Sec. VI, Fig. 4 |
| C5a | Dilation couples linearly to the breathing mode A1 and shear to the amplitude doublet E2 (C6v); eliminating A1 lowers only the longitudinal stiffness, by a term proportional to 1/omega_A1^2 that diverges at the saddle node | proved (one-mode); numerically checked | toy model on pinned lattices: c_T^2 to 2e-4, c_L^2 to 3e-3 (1e-2 at the two states nearest the fold); full model mu_r = 1.5: 1/omega_A1^2 term in c_L^2, absent in c_T^2 (86 times smaller) | Sec. VI, Eqs.; Fig. 6 (appendix) | Prior work: same structure for the phase diffusion constants of dissipative hexagons (Echebarria & Perez-Garcia 1998, Eqs. (12), (13)); new here: inertial form, statement by representations, test in the full problem (mu_r = 1.5, 2), g_A from the fourth-order energy (s = 1.01 at mu_r = 1.5, with caveat). |
| C5b | Size of the softening window grows with the depth of the subcritical range: eps - eps_sn ~ 1e-5 at mu_r = 1.5; at mu_r = 3 on the lattice pinned at k_c c_L falls 0.75 -> 0.13 with c_T within 10 %; on the stress-free lattice at mu_r = 3 both speeds fall by about 35 % between eps = -0.003 and -0.100 with c_L/c_T = 1.71-1.76 | numerically checked | mu_r = 1.5: DN series, nmax 4/5 agree to 1e-4; mu_r = 2: mapped DN, c_L^2 linear in 1/omega_A1^2, coefficient 2.6e-3 pinned (nmax 4: 2.8e-3) and 5.8e-4 stress-free, c_T within 0.7 %; mu_r = 3: BEM only, n = 12/16 agree to 0.3 % | Sec. VI, Fig. 2; verb "find" for mu_r = 1.5 and 3 separately, no general law claimed |
| C6 | Inertia is phase inertia; a particle picture would give c ~ R^(1/2); fluid speed/pattern speed = sqrt(3) k_c R | proved (leading order) | toy model to 2e-3 | Sec. III, dashed line in Fig. 2 |
| C7 | Viscous phonons obey one universal equation; diffusion D = c^2/(2 nu k_c^2) for Q -> 0; crossover Q_c = 0.7625; Lamb damping for Q -> inf | proved within the reduction (flat-layer impedance, leading order) | toy model, 82 roots; ferrofluid states (flat-layer response on every plane wave, curved-state inertia): roots within 0.04 for mu_r = 1.5, k_c R <= 0.085; tall spikes (mu_r = 2, eps = 0.1) need nu k_c^2 -> a nu k_c^2, a = (rho/(m k_c^2)) sum abs(G) abs(t_G)^2 = 1.51 (derived for Q -> 0 and Q -> inf) | Sec. VII, Fig. 5, Eq. (arate) |
| C8 | Overdamped limit reproduces D_par = 3 D_perp of dissipative hexagons | proved | toy model to 3e-4; literature value | Sec. VII (one paragraph) |
| C9 | Finite mu_r cubic vertex = beta x conductor vertex; equals the conducting/dielectric-liquid coefficients | proved; literature agreement | collocation, FFT to 1e-10 | Appendix A |
| C10 | Ridge patterns are smectic: c^2 = sigma k_c/rho across, omega^2 = q^4/(4 k_c) along, tension k f'(k) | proved (leading order) | toy model to 1e-4 | Appendix D (or Sec. III paragraph) |
| C11 | Finite depth: c_T lowered through G0 and L'', its field dependence about 1 % or less; c_L/c_T below sqrt(3) and field dependent | numerically checked | mu_r = 1.5, k_c h = 2, 0.7, 0.5, one solver (nmax 4, 5 at 0.7); three-mode estimate explains 54-75 % of the drop of c_L for k_c h <= 0.7 | Discussion, range of validity |
| C12 | mu_r = 10, lattice pinned at k_c: c_T = 0.325-0.375 while R grows 3.6 times; c_L < c_T towards the saddle node | numerically checked | boundary elements, one route (stress differences); Bloch check of c_T at one state, 1-5 %; not part of C2b | Sec. V, Table II, Appendix C |

## W1. Not in this paper

K-point Dirac cones, the triad phase Theta as a Dirac mass, valley edge modes (Paper II); frozen
lattices and colloid transport; nonlinear magnetisation M(H); mu_r = 10; melting and defects;
Faraday (ac) driving; the square lattice beyond C66 = 0 at O(R^2) (one sentence).

## W1. Reader and journal

Physical Review E, Regular Article (pattern formation, fluid interfaces). Alternative: Physical
Review Fluids. Companion to Paper II (wave crystal and Theta topology), readable on its own.

## W2. Figures

| Figure | What the reader learns | Claim | Place |
|---|---|---|---|
| Fig. 1 | The crystal, its Brillouin zone, the four kinds of Gamma modes | C1 | main (done) |
| Fig. 2 | Sound speeds stay at the leading-order values over a tenfold amplitude range; longitudinal softening near the saddle node | C2b, C5, C6 | main (done) |
| Fig. 3 | Six pattern bands, acoustic slopes | C3 | main (done) |
| Fig. 4 | Subcritical branches, A1 softening, range of the B1 formula | C4 | main (done) |
| Fig. 5 | Universal viscous crossover | C7 | main (done) |
| Fig. 6 (drawn) | A soft breathing mode softens only the longitudinal sound: toy model on pinned lattices against the strain-amplitude formula | C5a | Appendix B |
| Fig. 7 (drawn) | Ridge crystal: omega = c q across, omega ~ q^2 along | C10 | Appendix D |
| Table I | Representative numbers: per mu_r the saddle node, k*, k_c R range, c_T, c_L, solver | C2b, C4 | main |
| Table II | Symmetry -> consequence | C1 | Sec. II |
| Table III | Leading-order check of the toy model: mu, lambda, m, c_T, c_L/c_T, D_perp, D_par/D_perp at three amplitudes (replaces the earlier Fig. 6 plan: nine numbers read better as a table) | C2a, C8 | Appendix B |

## W2. Section outline (one key sentence each)

I. Introduction. A self-organised spike lattice is a crystal whose constituents are not particles:
what sets its sound speed?
II. Model and symmetries. Deep inviscid ferrofluid layer as a Hamiltonian system in (zeta, psi);
L(k) = rho g + sigma k^2 - A_m k; the hexagon breaks translations to a lattice with point group C6v,
which fixes the mode content (Fig. 1, Table II).
III. Phase elasticity and inertia. A slowly varying displacement changes only the lengths of the
three wave vectors, giving lambda = mu, while the fluid carried by the displacement sits at k_c,
giving m; R^2 cancels in c (C2a, C6); ridge patterns by the same steps (C10, pointer to appendix).
IV. Methods. Three independent static solvers and the Bloch linearisation; chain of checks
(flat dispersion, cubic vertex, toy model, solver cross-check); search range in mu_r and eps.
V. Nonlinear crystal. The speeds stay near the leading-order values (Fig. 2, Table I) and the bands
have the predicted layout (Fig. 3).
VI. Optical modes and the saddle node. Hexagons are subcritical; A1 softens at the saddle node,
B1 follows the cubic coefficient at small amplitude (Fig. 4). Symmetry allows a linear coupling of
dilation to A1 and of shear to E2 only, so the soft A1 mode takes the longitudinal speed with it
and leaves the transverse one (formula; Fig. 2, Fig. 6).
VII. Viscous damping. Replacing the inertia by the flat-layer impedance gives one universal equation
with a crossover at Q_c (Fig. 5); the overdamped limit is the known phase diffusion.
VIII. Discussion. Measurable predictions (speed about 6 cm/s independent of field in a deep layer;
tracer speed ratio sqrt(3) k_c R; propagation window set by Q_c); range of validity (mu_r, depth,
linear magnetisation); what would distinguish the particle picture.
IX. Conclusion.
Appendices. A: cubic vertex for finite mu_r and the conductor limit. B: toy-model checks. C:
numerical details and convergence. D: ridge patterns.

## New calculations (run 2026-12-20; none is in the manuscript text yet)

| # | Calculation | Result | Status |
|---|---|---|---|
| N1 | Speeds closer to the saddle node, spectral solvers | mu_r = 1.5 (series, nmax 5, five states with eps - eps_sn = 3e-6 ... 4e-4): c_T/c_T0 = 0.9916-0.9903 (no feature); c_L/c_T = 1.7062, 1.7156, 1.7166, 1.7168, 1.7164, i.e. c_L softens only within 3e-5 of the fold; fit c_L^2 = a + a_1 R - b/omega_A1^2 over seven states: b = 6.5e-6, residual 2.4e-4; same fit for c_T^2: b = -8e-8. mu_r = 2, lattice pinned at k_c (mapped, nmax 5, four states with omega_A1^2 = 0.048 ... 0.0064, k_c R = 0.110 ... 0.092): c_L = 0.727, 0.708, 0.667, 0.425 while c_T = 0.468-0.471; c_L^2 = 0.585 - 2.58e-3/omega_A1^2 (residual 2.8e-3); slope of c_T^2 is 0.6 % of that; nmax 4 gives 2.83e-3. mu_r = 2 stress-free (mapped, nmax 5, eight states from eps = -0.0258 to -0.0308; no solution at -0.0309, so the stress-free family ends between, below the pinned-lattice fold at -0.03038): k* = 0.960 ... 0.972, k_c R = 0.120 ... 0.094, omega_A1^2 = 0.065 ... 0.0065; c_T = 0.4595-0.4627 (0.7 %); c_L = 0.763, 0.760, 0.758, 0.756, 0.754, 0.751, 0.745, 0.712; c_L^2 = a + a_1 R - b/omega_A1^2 with b = 5.8e-4 (residual 1.2e-3), same fit for c_T^2: b = -1.4e-5. nmax 6 at eps = -0.0296 agrees to 0.5 % (c_L 0.761 against 0.758) | done (data: branch bem-speed-scan, `dn_free_speeds_mu2_n5.jsonl`, `dn_pinned_speeds_mu2.jsonl`) |
| N2 | Stress-free mu_r = 3 (BEM) | eps = -0.0995 converged (n = 12): k* = 0.816, k_c R = 0.148, c_T = 0.297, c_L = 0.509. eps = -0.003 at n = 16: k* = 0.8916, c_T = 0.4597, c_L = 0.8088 (n = 12: 0.4582, 0.8067). The cell solver's c_L = 0.766 (chi = 2, N = 24) is the under-resolved one: its own Goldstone eigenvalue is -0.031 instead of 0 | done; Table I takes the BEM values for mu_r = 3; the mu_r = 3 panel of Fig. 3 needs a remark or a finer cell-solver run |
| N3 | Mechanism of the softening | Symmetry rule and one-mode formula c_L^2 = (regular) - k^3 (d^2f/dR dk)^2/(24 m omega_A1^2); toy model: c_T^2 to 2e-4, c_L^2 to 3e-3; in the ferrofluid the coupling constant is not the cubic vertex alone (measured b is 4 % of that estimate at mu_r = 1.5) | done (PR #8, notes/strain_amplitude_coupling.md) |
| N4 | Appendix figures | Fig. 6 redrawn as the test of N3 (proposed); Fig. 7 from a 25-point q scan (across: omega^2/(k_p q^2) = 0.9997 at q = 0.002, 0.90 at q = 0.25; along: omega^2 = q^4/4k_p to 3e-3 up to q = 0.5) | done (PR #4, PR #6) |
| N5 | Finite depth (C11) | run on branch claude/loving-albattani-fp5hcu (`data/depth_phonons_*`, `data/depth_hybrid_*`) | done, in the Discussion |

Open after these runs: (i) none for mu_r = 2 (the coefficient b is 4.4 times smaller on the stress-free lattice than on the pinned one); (ii) a closed form of the coupling constant
needs the quartic coefficient G(k) off k_c; (iii) the stress-free mu_r = 3 softening of both
speeds is described, not explained (profile far from one-mode); (iv) whether the ferrofluid branch
has an interval with c_L^2 < 0 above the fold: the mu_r = 2 pinned-lattice fit extrapolates to
c_L^2 = 0 at omega_A1^2 = 0.0044, above the fold, but no state was computed there (conjecture).

## References: status

Verified by DOI (Crossref record matches title, first author, year): Cowley & Rosensweig 1967
(10.1017/S0022112067001697); Gailitis 1977 (10.1017/S0022112077000731); Friedrichs & Engel 2001
(10.1103/PhysRevE.64.021406); Zubarev & Zubareva 2001 (10.1134/1.1387535); Craig & Sulem 1993
(10.1006/jcph.1993.1164); Zakharov 1968 (10.1007/BF00913182); Newell & Whitehead 1969
(10.1017/S0022112069000176); Segel 1969 (10.1017/S0022112069000127); Lauzeral, Metens & Walgraef
1993 (10.1209/0295-5075/24/9/002); Sushchik & Tsimring 1994 (10.1016/0167-2789(94)90028-0);
Echebarria & Perez-Garcia 1998 (10.1209/epl/i1998-00315-2); Lange, Reimann & Richter 2000
(10.1103/PhysRevE.61.5528); Richter & Barashenkov 2005 (10.1103/PhysRevLett.94.184503);
Gollwitzer et al. 2007 (10.1017/S0022112006003466); Bohlius, Pleiner & Brand 2011
(10.1143/PTP.125.1). Bibliographic match only; none of these was re-read in full for this list,
and retraction status was not checked. arXiv seen earlier: Hoyle 2000; Goldman et al. 2003;
Falcon group 2009; Reimann et al. 2005; Groves & Horn 2018. Unverified: Kuznetsov & Spektor 1976
(no DOI found); Lamb, Hydrodynamics (book, viscous waves).
