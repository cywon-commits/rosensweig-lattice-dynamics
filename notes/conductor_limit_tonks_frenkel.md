# mu_r -> infinity: comparison with conducting and dielectric liquids in an electric field

Plan stage 3, item 2 (second half). Test: `tests/test_conductor_limit.py`.

## Correspondence

A deep ferrofluid of permeability mu_r in a normal field and a deep liquid of permittivity
eps_d in a normal electric field obey the same electro/magnetostatics. With A_m = E^2/4pi
(Gaussian, Tonks-Frenkel) the flat dispersion rho w^2 = |k| L(k) is the same, and so is
the cubic energy.

| quantity | this package (mu_r -> inf) | conducting liquid |
|---|---|---|
| cubic energy | U3 = (A_m/2) int zeta [ abs(grad zeta)^2 - (abs(D) zeta)^2 ] | H3 = (E^2/8 pi rho) int eta [ (grad eta)^2 - (k eta)^2 ], Zubarev & Zubareva 2001 |
| triad term, eta = sum A_j e^{i k_j r} + c.c., per unit density, at critical field | -3 g k_c (A1 A2 A3 + c.c.) | -3 g k0 (A1 A2 A3 + c.c.), their Eq. 35 |
| finite permeability / permittivity | all nonlinear terms x beta = (mu_r - 1)/(mu_r + 1) | x p = (eps - 1)/(eps + 1), Zubarev & Zubareva (arXiv:physics/0408115) |
| ferrofluid normalisation, zeta = sum A_n cos | gamma = (3/4) beta (1 + eps) | gamma_inf = (3/4) eta k^2, eta = chi/(2 + chi), Friedrichs & Engel 2001 |

The test evaluates U3 on a triad by FFT and finds the conductor coefficient -3 g k_c and
F&E's 3/4 to 1e-10. Kuznetsov & Spektor (1976) and Gailitis (1977) worked to first order in
(eps - 1) or chi, so they fix only the small-beta slope, which agrees.

So the finite-mu vertex = beta x (conductor vertex), derived here from the transmission
problem and checked by Rayleigh collocation, is the same statement as the dielectric
factor p of Zubarev & Zubareva, and the mu -> inf vertex is the Tonks-Frenkel one.

## Consequence: no weakly nonlinear saturation near the conductor limit

With the quartic coefficients of the self-consistent-cycle notes (they reproduce F&E at
90 and 120 degrees), g = 5/16 - beta^2 and h(120) = [12 sqrt3 - 15 + (2 - 37 sqrt3) beta^2]/16,
the hexagon quartic G = g + 2h is

| beta | chi | G |
|---|---|---|
| 0.2 | 0.5 | +0.685 |
| 0.344 | 1.048 | 0 |
| 0.5 | 2 | -1.155 |
| 1 | inf | -7.73 |

G changes sign at chi = 1.048, F&E's chi_H. Beyond it, and in the conductor limit, quartic
terms do not saturate the hexagon. This matches Zubarev & Zubareva's statement that for a
perfectly conducting liquid the higher nonlinearities do not saturate the three-wave
instability and growth is explosive (cusp formation). Real ferrofluids saturate through the
nonlinear M(H), which the linear-mu model lacks.

Conjecture: the stalled convergence of the mapped DN solver at mu_r = 10 (branch
claude/loving-albattani-fp5hcu) may reflect this missing saturation (sharpening towards a
cusp) and not only the discretisation. Not checked.

## Sources

- N. M. Zubarev, O. V. Zubareva, Technical Physics 46, 806 (2001), doi:10.1134/1.1387535; arXiv:physics/0408112.
- N. M. Zubarev, O. V. Zubareva, "Sufficient integral criteria for instability of the free charged surface of an ideal liquid", arXiv:physics/0408115 (only the dielectric factor p was read).
- N. M. Zubarev, O. V. Zubareva, Technical Physics Letters (2000), doi:10.1134/1.1262853 (abstract only).
- R. Friedrichs, A. Engel, Phys. Rev. E 64, 021406 (2001), doi:10.1103/PhysRevE.64.021406; arXiv:nlin/0102004.
- E. A. Kuznetsov, M. D. Spektor, Sov. Phys. JETP 44, 136 (1976) (OCR copy read in part).
- A. Gailitis, J. Fluid Mech. 82, 401 (1977), doi:10.1017/S0022112077000731 (not read).
