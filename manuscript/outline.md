# Paper I: W1 (story) and W2 (figures, section outline)

Draft of 2026-12-20, awaiting confirmation. Writing guide: W1-W8; the body (W3) is not written
before this file is confirmed. Units and symbols as in `figure_captions.md`.

## W1. Key sentence (candidates)

K1 (recommended). We show that the acoustic phonons of the Rosensweig spike crystal are phase
modes whose stiffness and inertia both scale with the squared pattern amplitude, so that at
leading order the sound speeds, c_T = (1/2)(g sigma/rho)^(1/4) and c_L = sqrt(3) c_T, are fixed by
the flat-surface spectrum and do not depend on field, permeability, or amplitude; nonlinear
calculations find them within about 10 % of these values except near the saddle node, where the
longitudinal mode softens.

K2 (broader). K1 plus: viscosity turns these phonons diffusive below a universal scaled wave
number, Q_c = 0.7625.

K3 (symmetry first). The spike lattice is a two-dimensional crystal with two acoustic and four
optical pattern branches classified by C6v; the acoustic speeds are those of K1.

Verbs: "show/derive" only for the leading-order statements (proved); "find" for the nonlinear
numbers (numerically checked, several solvers); "indicate" for the softening (one solver, one mu_r).

## W1. Claims, grades, robustness, place

| # | Claim | Grade | Robustness | Place |
|---|---|---|---|---|
| C1 | Six pattern modes per wave vector; at Gamma A1 + E2 + E1 + B1; E1 = two acoustic phonons | proved | C6v characters; confirmed by two nonlinear solvers | Sec. II, Fig. 1 |
| C2a | lambda = mu = (3/8) L''(k_c) k_c^2 R^2, m = 3 rho k_c^2 R^2/G0(k_c), hence c_T^2 = L'' G0/(8 rho), c_L = sqrt(3) c_T | proved (leading order) | toy model to 2e-4; mu and m separately | Sec. III, Eqs. |
| C2b | Nonlinear hexagons: c_T within 10 %, c_L within 12 % of C2a on the stress-free lattice, mu_r = 1.3-2 from the saddle node to eps = 0.2, mu_r = 3 at eps = 0 | numerically checked | three solvers; cross-check 0.3-1 % | Sec. V, Fig. 2, Table I |
| C3 | Band layout of the nonlinear crystal as predicted; acoustic slopes | numerically checked | one solver, mu_r = 1.5, 2, 3 at eps = 0 | Sec. V, Fig. 3 |
| C4 | Subcritical branches; A1 softens towards the saddle node; B1 follows 9 beta (1 + eps) g k_c^2 R only at small amplitude | numerically checked | two solvers for B1; A1 exponent 1/2 toy model only | Sec. VI, Fig. 4 |
| C5 | Longitudinal sound softens towards the saddle node (mu_r = 3: c_L 0.75 -> 0.13, c_T changes 10 %) | numerically checked, single method | BEM only, one mu_r, mesh-checked at 3 states; mechanism (A1 coupling) not derived | Sec. VI, Fig. 2; wording "indicate" |
| C6 | Inertia is phase inertia; a particle picture would give c ~ R^(1/2); fluid speed/pattern speed = sqrt(3) k_c R | proved (leading order) | toy model to 2e-3 | Sec. III, dashed line in Fig. 2 |
| C7 | Viscous phonons obey one universal equation; diffusion D = c^2/(2 nu k_c^2) for Q -> 0; crossover Q_c = 0.7625; Lamb damping for Q -> inf | proved within the reduction (flat-layer impedance, leading order) | toy model, 82 roots; not checked on nonlinear states | Sec. VII, Fig. 5 |
| C8 | Overdamped limit reproduces D_par = 3 D_perp of dissipative hexagons | proved | toy model to 3e-4; literature value | Sec. VII (one paragraph) |
| C9 | Finite mu_r cubic vertex = beta x conductor vertex; equals the conducting/dielectric-liquid coefficients | proved; literature agreement | collocation, FFT to 1e-10 | Appendix A |
| C10 | Ridge patterns are smectic: c^2 = sigma k_c/rho across, omega^2 = q^4/(4 k_c) along, tension k f'(k) | proved (leading order) | toy model to 1e-4 | Appendix D (or Sec. III paragraph) |
| C11 | Finite depth makes c field dependent | formula only | not computed | one sentence in Discussion |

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
| Fig. 6 (new) | Leading-order check: mu, lambda, m and c of the toy model against amplitude; phase diffusion | C2a, C8 | Appendix B (data exist) |
| Fig. 7 (new) | Ridge crystal: linear branch across, q^2 branch along | C10 | Appendix D (needs a q scan) |
| Table I | Representative numbers: per mu_r the saddle node, k*, k_c R range, c_T, c_L, solver | C2b, C4 | main |
| Table II | Symmetry -> consequence | C1 | Sec. II |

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
B1 follows the cubic coefficient at small amplitude (Fig. 4); the longitudinal speed softens with
A1 (Fig. 2).
VII. Viscous damping. Replacing the inertia by the flat-layer impedance gives one universal equation
with a crossover at Q_c (Fig. 5); the overdamped limit is the known phase diffusion.
VIII. Discussion. Measurable predictions (speed about 6 cm/s independent of field in a deep layer;
tracer speed ratio sqrt(3) k_c R; propagation window set by Q_c); range of validity (mu_r, depth,
linear magnetisation); what would distinguish the particle picture.
IX. Conclusion.
Appendices. A: cubic vertex for finite mu_r and the conductor limit. B: toy-model checks. C:
numerical details and convergence. D: ridge patterns.

## New calculations to report before use

| # | Calculation | Needed for | Cost |
|---|---|---|---|
| N1 | Speeds of mu_r = 2 (spectral, pinned and stress-free) closer to the saddle node | whether C5 holds beyond mu_r = 3 | minutes to tens of minutes |
| N2 | Stress-free mu_r = 3: converge the eps = -0.0995 state; resolve c_L 0.807 (BEM n = 12) against 0.766 (cell solver) | Table I, Fig. 2 | about 1 h |
| N3 | Analytic: relaxed bulk modulus B - g^2/kappa(A1) near the saddle node | mechanism sentence for C5 | analytic |
| N4 | Toy-model scan for Fig. 6 and ridge q scan for Fig. 7 | appendix figures | minutes |
| N5 | Finite depth (C11) | only if kept as more than one sentence | hours |

## References: status

Verified by DOI in this project: Friedrichs & Engel 2001; Gailitis 1977 (bibliographic only);
Zubarev & Zubareva 2001. arXiv seen: Echebarria & Perez-Garcia 1998; Hoyle 2000; Goldman et al.
2003; Falcon group 2009; Reimann et al. 2005; Groves & Horn 2018. Unverified: Cowley & Rosensweig
1967; Craig & Sulem 1993; Zakharov 1968; Lamb (viscous waves); Kuznetsov & Spektor 1976;
Newell-Whitehead/Segel 1969.
