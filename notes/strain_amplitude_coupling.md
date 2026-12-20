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

## Ferrofluid [leading-order derivation; numerical test = N1]

The magnetic cubic vertex scales as k^2 in a deep layer (no other length), Gamma(k) = Gamma_1 k^2
with Gamma_1 = 6 beta (1 + eps) (from omega_B1^2 = (3/2) Gamma k R = 9 beta (1 + eps) k^2 R).
With f = 3 L R^2 - Gamma(k) R^3 + ..., the coupling constant is d^2 f / dR dk = 6 L' R - 3 Gamma' R^2.
On the stress-free lattice L' = Gamma' R / 3, so the coupling does not vanish:
d^2 f / dR dk = -Gamma' R^2. The singular part of the longitudinal speed is

    c_L^2 = (regular) - Gamma_1^2 k^4 R^2 / (18 w_A^2) = (regular) - 2 beta^2 (1 + eps)^2 k^4 R^2 / w_A^2

Consequences, as dependences:
- only c_L is singular at the saddle node; c_T is regular there (symmetry);
- the width of the softening window grows with the cubic vertex, i.e. with beta and with the
  depth |eps_sn| of the subcritical range (Gamma R_sn ~ 8 |eps_sn|): negligible for mu_r <= 1.5,
  visible for mu_r = 2, wide for mu_r = 3;
- c_L^2 reaches zero slightly above the fold (R - R_sn of order |eps_sn| R_sn), so the last piece
  of the upper branch is unstable to long-wave compression.

Not included: the O(kR) correction to the phase inertia from the first-order Dirichlet-Neumann
vertex and the regular O(R) terms; they do not change the 1/w_A^2 term.
