# Strain-amplitude coupling: why the longitudinal sound softens at the saddle node (N3)

2026-12-20. Code: `scripts/toy_fold_softening.py`, data `data/toy_model/fold_softening.csv`,
tests `tests/test_fold_softening.py`. Units rho = g = sigma = 1, deep layer (G0 = k).

## Symmetry statement

Under C6v the uniform strain splits into A1 (dilation theta = div u) and E2 (the two shear
components). The six first-shell modes split into E1 (the two phonons), B1 (triad phase), and the
amplitude modes A1 (breathing, r_1 = r_2 = r_3) and E2 (r_1 + r_2 + r_3 = 0). A term linear in
strain and linear in an amplitude mode is allowed only between equal irreducible representations:

    dilation <-> breathing mode A1,        shear <-> amplitude doublet E2.

The transverse phonon carries pure shear, the longitudinal phonon carries shear and dilation.
Therefore a soft A1 mode (saddle node) softens only c_L; a soft E2 mode (hexagon-stripe
instability) lowers c_T^2 and c_L^2 by the same amount.

## One-mode calculation (toy model)

zeta = sum_j 2 (R + r_j) cos[k_j . (x - u)], local wave numbers kap_j = |k_j - grad(k_j . u)|:

    f = sum_j L(kap_j) R_j^2 - 4 gam R_1 R_2 R_3 + (g4/4) [6 sum R_j^4 + 24 sum_{i<j} R_i^2 R_j^2]

Static state: L = 2 gam R - 15 g4 R^2. Second order in (r_j, grad u):

- amplitude stiffness kap_A = 60 g4 R^2 - 4 gam R (zero at the saddle node R = gam/15 g4),
  kap_E = 8 gam R - 12 g4 R^2 (zero at the stripe instability);
- frozen elasticity with pre-stress: C_T = (3/8) L'' k^2 R^2 + (9/8) L' k R^2,
  C_L = (9/8) L'' k^2 R^2 + (3/8) L' k R^2;
- coupling: sum_j 2 L' R r_j dkap_j, with dkap_j = -k khat_j khat_j : grad u.

With m = 3 k R^2 (phase inertia) and the Gamma-point frequencies w_A^2 = k kap_A / 2,
w_E^2 = k kap_E / 2 (amplitude inertia 6/k), eliminating r_j for q -> 0 gives

    c_T^2 = L'' k / 8 + 3 L' / 8 - L'^2 k^2 / (4 w_E^2)
    c_L^2 = 3 L'' k / 8 + L' / 8 - L'^2 k^2 / (4 w_E^2) - L'^2 k^2 / (2 w_A^2)        (*)

In this model the coupling constant is L'(k): it vanishes on the stress-free lattice, which is why
the stress-free toy hexagons showed c_L^2 / c_T^2 = 3.000 down to the fold.

## Check against the full toy model [numerically checked]

Lattice pinned at kp = 1.01 and 1.02 (gam = 0.1, g4 = 1), eps from 2e-5 to 3.2e-3 above the fold,
q = 2e-3; (*) with the measured w_A, w_E:

| kp | eps - eps_sn | c_T^2 Bloch | c_T^2 (*) | c_L^2 Bloch | c_L^2 (*) |
|---|---|---|---|---|---|
| 1.01 | 2e-5 | 0.2239 | 0.2240 | 0.2225 | 0.2331 |
| 1.01 | 1e-4 | 0.2302 | 0.2303 | 0.5466 | 0.5491 |
| 1.01 | 3.2e-3 | 0.2499 | 0.2499 | 0.7452 | 0.7454 |
| 1.02 | 2e-5 | 0.1296 | 0.1297 | -1.279 | -1.269 |
| 1.02 | 1e-4 | 0.1533 | 0.1534 | -0.057 | -0.050 |
| 1.02 | 4e-4 | 0.1800 | 0.1802 | 0.4245 | 0.4262 |
| 1.02 | 3.2e-3 | 0.2222 | 0.2223 | 0.6894 | 0.6897 |

c_T^2 agrees to 2e-4 everywhere; c_L^2 to 3e-3 except at the two points closest to the fold
(1e-2). c_L^2 < 0 at kp = 1.02 is a long-wave compressional instability of the pinned lattice just
above the fold (the conservative counterpart of the longitudinal phase instability of hexagons).
The earlier pinned-lattice result (eps = 0.02 at kp = k_c: c_T^2 and c_L^2 both lowered by 0.46
of the leading-order c_T^2) is the E2 term of (*).

## Ferrofluid

General form (any energy per area f(R, k) of the hexagon at lattice wave number k, phase inertia m,
breathing-mode stiffness d^2 f/dR^2 = 6 w_A^2 / k at leading order):

    c_L^2 = (regular) - k^3 (d^2 f/dR dk)^2 / (24 m w_A^2),      c_T^2 regular at the saddle node.

Equivalently, with the static response of the amplitude to the lattice constant at fixed field,
c_L^2 = (frozen) - (w_A^2 / 2) (d ln R / dk)^2, and on the stress-free lattice
m (c_L^2 - c_T^2) = (k^2 / 4) e''(k) with e(k) the energy per area minimised over the amplitudes.

The coupling constant d^2 f/dR dk = 6 L' R - 3 Gamma' R^2 + 4 G' R^3 contains the k-derivatives of
the cubic coefficient Gamma(k) (magnetic vertex, proportional to k^2; Gamma = 6 beta (1 + eps) k^2,
from omega_B1^2 = (3/2) Gamma k R = 9 beta (1 + eps) k_c^2 R at k = k_c) and of the quartic
coefficient G(k). At the saddle node R_sn = 3 Gamma / 8 G the two are of the same order, so the
cubic vertex alone does not give the coupling.

Numerical test in the full model [numerically checked], mu_r = 1.5 (DN series, nmax 5; nine
stress-free states with eps - eps_sn from 3e-6 to 5e-3; data on the branch bem-speed-scan,
`data/dn_phonons_mu1.5*.npz`): a fit c^2 = a + a_1 R - b / w_A^2 to the seven states nearest the
fold gives

- longitudinal: b = 6.5e-6, largest residual 2.4e-4 (c_L / c_T falls from 1.717 to 1.706 at
  eps - eps_sn = 3e-6);
- transverse: b = -8e-8, i.e. zero within the accuracy (86 times smaller).

So the symmetry selection (only c_L is singular) holds in the full ferrofluid model. The strength
b is 4 % of the estimate with the cubic vertex alone, 2 beta^2 (1 + eps)^2 k^4 R^2: the
k-dependence of the quartic coefficient cancels most of it at mu_r = 1.5. A closed form of b needs
G(k) off k_c, which is not derived here.

mu_r = 2 (mapped DN, nmax 5, lattice pinned at k_c; `data/dn_pinned_speeds_mu2.jsonl` on the branch
bem-speed-scan): four states with w_A^2 = 0.048 ... 0.0064 give c_L = 0.727, 0.708, 0.667, 0.425 and
c_T = 0.468-0.471; c_L^2 = 0.585 - 2.58e-3 / w_A^2 (largest residual 2.8e-3; nmax 4: 2.83e-3), and the
slope of c_T^2 is 0.6 % of that. The coefficient is 0.3 of the cubic-vertex-only estimate
(d^2 f/dR dk = 6 L' R - 3 Gamma' R^2). The fit reaches c_L^2 = 0 at w_A^2 = 0.0044, above the fold;
no state was computed there.

mu_r = 2 on the stress-free lattice (mapped DN, nmax 5, `data/dn_free_speeds_mu2_n5.jsonl`): eight
states from eps = -0.0258 to -0.0308 (the family ends before -0.0309), w_A^2 = 0.065 ... 0.0065:
c_T = 0.4595-0.4627 (0.7 %), c_L = 0.763 ... 0.712; c_L^2 = a + a_1 R - b / w_A^2 with b = 5.8e-4
(residual 1.2e-3), 4.4 times smaller than on the pinned lattice; for c_T^2, b = -1.4e-5.

mu_r = 3 (BEM): on the lattice pinned at k_c (L'(k_c) = -2 eps = 0.22 near the fold, large coupling)
c_L falls from 0.75 to 0.13 while c_T changes by 10 %. On the stress-free lattice both speeds fall
towards the fold (c_T 0.460 -> 0.391 -> 0.297, c_L 0.809 -> 0.683 -> 0.509 at eps = -0.003, -0.075,
-0.100) with c_L / c_T = 1.71-1.76: there the profile is far from one-mode (k zeta_max = 1.8 at
k R = 0.12), and the one-mode formula is not a quantitative guide.

Consequences, as dependences:
- only c_L is singular at the saddle node; c_T is regular there (symmetry);
- the softening window widens with the depth |eps_sn| of the subcritical range: eps - eps_sn of
  order 1e-5 at mu_r = 1.5, of order 1e-2 at mu_r = 3 (pinned lattice);
- on a pinned lattice c_L^2 can pass through zero above the fold (toy model, kp = 1.02): a
  long-wave compression instability, the conservative counterpart of the longitudinal phase
  instability of hexagons (Lauzeral, Metens, Walgraef 1993; Sushchik, Tsimring 1994; Echebarria,
  Perez-Garcia 1998). Whether the ferrofluid branch has such an interval is not established:
  BEM gives c_L^2 = 0.016 > 0 at the last computed state.
