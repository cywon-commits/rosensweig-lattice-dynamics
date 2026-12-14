# Toy model checks of (I-1)-(I-3), the phase-diffusion limit, and the viscous crossover (I-5)

Plan stage 3, items 1-2, and prediction (I-5). Units rho = g = sigma = 1 (k_c = 1).
Code: `src/rosensweig_ld/toy_hex.py`, `src/rosensweig_ld/viscous.py`;
runs: `scripts/toy_phonons.py`, `scripts/toy_viscous_crossover.py`;
figure: `figures/fig_viscous_crossover.py`; data: `data/toy_model/`;
tests: `tests/test_toy_and_viscous.py`.

## Model

F = 1/2 <zeta L zeta> - (gam/3) <zeta^3> + (g4/4) <zeta^4>,  L(k) = 1 + k^2 - 2(1 + eps)|k|,
gam = 0.1, g4 = 1. The hexagon is solved by Newton on the primitive cell (36 x 36),
inversion symmetry imposed, at the stress-free lattice wavenumber kp* (minimum of the
free energy per area; kp* = 1.00497, 1.00984, 1.01921 for eps = 0.005, 0.01, 0.02,
within 0.1 % of the minimum 1 + eps of L). Bloch problems use 17 x 17 plane waves.

Displacements, elastic constants and masses are read from each eigenvector by
projecting it on the phase mode -u . grad zeta_0 e^{i q x}:
mu = <c, U'' c>/(q^2 |u|^2) (transverse), lambda + 2 mu likewise (longitudinal),
m = <c, |k|^{-1} c>/|u|^2.

## 1. Inviscid phonons: (I-1)-(I-3)

Predictions: mu = lambda = (3/4) kp^2 R^2, m = 3 kp R^2, c_T^2 = kp/4, c_L^2 = 3 c_T^2.

| k_c R | c_T^2 | c_L^2/c_T^2 | mu | lambda | m |
|---|---|---|---|---|---|
| 0.034 | 0.9998 | 3.000 | 0.9998 | 0.9998 | 1.0000 |
| 0.044 | 0.9989 | 3.000 | 0.9990 | 0.9992 | 1.0002 |
| 0.060 | 0.9929 | 3.004 | 0.9937 | 0.998 | 1.0008 |

(ratios to the prediction, q -> 0 by a + b q^2 over the two smallest q; `toy_inviscid.csv`).

- The deviation grows much faster than R^2: it tracks the softening of the doubly
  degenerate E2 amplitude mode (Gamma-point Hessian eigenvalue 6.7e-3, 6.2e-3, 4.1e-3,
  1.6e-3, 4.5e-4 for eps = 0.005 ... 0.035; negative at eps = 0.04, where the toy
  hexagon is unstable to stripes; `toy_gamma_modes.csv`).
- omega^2/q^2 has a direction-dependent q^2 correction (largest for transverse along
  Gamma-K), allowed by C6v at next order; its coefficient grows as R decreases.
- Pre-stressed lattice kp = k_c = 1 at eps = 0.02 (L'(k_c) = -2 eps): c_T^2 = 0.54 of
  the prediction, mu = 0.54, lambda = 1.46, so lambda + mu = 2.00 x prediction: the
  pre-stress moves stiffness from shear to lambda and leaves the bulk modulus
  (numerical observation; `toy_fixed_kc.csv`).

## 2. Overdamped limit: phase diffusion

Relaxational dynamics d_t zeta = -Gamma(k) dF/dzeta. A displacement moves
zeta by -u . grad zeta_0, carried at |k| = kp, so the friction of u is
eta_f = <|d_x zeta_0|^2>/Gamma(kp) = 3 kp^2 R^2 / Gamma(kp), and

    D_perp = mu/eta_f = Gamma(kp) L''(kp)/8,   D_par = (lambda + 2 mu)/eta_f = 3 D_perp.

- Gamma = 1: the toy model is a Swift-Hohenberg-type equation with xi_0^2 = Gamma L''/2 = 1,
  and D_perp = 1/4, D_par = 3/4: the band-centre values of Echebarria & Perez-Garcia (1998).
- Deep-layer Stokes mobility Gamma = 1/(2 eta k) (flat relaxation rate L/(2 eta k)):
  D_perp = L''/(16 eta kp) = c_T^2/(2 nu k_c^2). The estimate D = c_T^2/gamma_ph of (I-5),
  gamma_ph = 2 nu k_c^2, is therefore exact in this limit at leading order.

Bloch relaxation rates (`toy_relaxational.csv`): D_perp/prediction = 0.9997, 0.9987, 0.9921
(Gamma = 1) and 0.9997, 0.9983, 0.9906 (Stokes) for k_c R = 0.034, 0.044, 0.060;
D_par/D_perp -> 3.000, 3.000, 3.004; friction within 3e-3 of the prediction.

## 3. Viscous crossover (I-5)

### Reduction

The phonon flow lives on q + k_j with |q + k_j| = kp + O(q). Replace the inviscid
kinetic operator rho/|k| by the exact linear impedance of a flat deep viscous layer,

    Z(k, w) = (rho/k) [ (2 nu k^2 - i w)^2 - 4 nu^2 k^4 sqrt(1 - i w/(nu k^2)) ],

(Lamb's free-wave dispersion is L(k) + Z(k, w) = 0). Projecting on the phase mode,
as for the mass, gives -3 kp^2 R^2 Z(kp, w) = mu q^2: the R^2 cancels once more and
every branch c (c_T or c_L) obeys one equation in Omega = w/(nu kp^2), Q = c q/(nu kp^2):

    Omega^2 + 4 i Omega + 4 [ sqrt(1 - i Omega) - 1 ] = Q^2 .

This is the flat viscous surface-wave dispersion with omega_0^2 replaced by c^2 q^2.
With w = sqrt(1 - i Omega), Re w > 0, it is the quartic

    w^4 + 2 w^2 - 4 w + 1 + Q^2 = 0,      Omega = i (w^2 - 1).

### Consequences

- Q -> 0: Omega = -i Q^2/2, i.e. diffusion with D = c^2/(2 nu k_c^2) (section 2), plus a
  fast overdamped root Omega -> -0.9126 i (x^3 + x^2 + 3x - 1 = 0, Omega = -i(1 - x^2)).
- The two overdamped roots merge at Q_c^2 = 4x - (1 + x^2)^2 with x^3 + x - 1 = 0:
  Q_c = 0.7625, Omega_c = -0.5344 i. This is the flat-surface critical damping
  y_c = Q_c^2/4 = 0.1454 carried over to the phonon. So
  q_c = 0.7625 nu k_c^2 / c, which is 0.38 of the order estimate q* = 2 nu k_c^2/c_T.
- Q -> infinity: Omega = Q - 2i - sqrt(2)(1 - i) Q^{-1/2} + ..., Lamb's damping 2 nu k_c^2,
  approached slowly (Im Omega = -1.53 at Q = 10, -1.86 at Q = 100).
- The friction seen by u is frequency dependent: 2 nu k_c^2 per unit mass when
  omega << nu k_c^2 (Stokes) and twice that (Lamb) when omega >> nu k_c^2.
  No constant-friction oscillator m u'' + eta_f u' captures both.

### Check against the full viscous Bloch problem

[U'' + Z(|q + G|, w)] c = 0 with Z on every plane wave, eps = 0.005, two viscosities,
transverse and longitudinal phonons along Gamma-M (`toy_viscous.csv`). With c taken
from the inviscid Bloch speed at the same q, all roots fall on the universal curve
(see `figures/fig_viscous_crossover.png`): 82 roots, nu = 0.005 and 0.01, Q = 0.08-8.6,
median |Omega_Bloch - Omega_universal| = 4e-5, largest 5e-3 at the largest q
(q/k_c = 0.06, longitudinal), as expected from the O(q/k_c) spread of |q + k_j|. Both
overdamped roots, including the fast one near -0.91 i, are reproduced. Phase-mode weight
of every root >= 0.995.

### Physical scale (rho = 1.2 g/cm^3, sigma = 30 mN/m; k_c = 626 1/m, lambda_c = 1.0 cm, c_T = 6.3 cm/s)

| eta (mPa s) | nu k_c^2 (1/s) | q_c/k_c, transverse | longest propagating wavelength, T | same, L | Omega at q = k_c/2 | quality Re/(2|Im|) |
|---|---|---|---|---|---|---|
| 5 | 1.63 | 0.032 | 32 cm (31 lambda_c) | 55 cm | 11.6 - 1.57 i | 3.7 |
| 20 | 6.54 | 0.127 | 8 cm (8 lambda_c) | 14 cm | 2.36 - 1.07 i | 1.1 |

The old order estimate q* = 2 nu k_c^2/c_T (0.083 and 0.33 k_c) overstated the diffusive
range by 1/0.38 = 2.6. Phonons near the zone edge are only weakly underdamped (quality
of a few at 5 mPa s), so the propagating window is real but modest. The value at
q = k_c/2 extrapolates the small-q reduction and is indicative only.

## Grade

- (I-1)-(I-3): [numerically checked] in the toy model.
- Phase-diffusion limit, D_par = 3 D_perp, D = c_T^2/(2 nu k_c^2): [proved] at leading order, [numerically checked].
- Universal viscous equation and Q_c = 0.7625: [proved] within the reduction (flat-layer
  impedance at k_p, leading order in R and q/k_c), [numerically checked] against the full
  viscous Bloch problem of the toy model. Not checked: the impedance of the curved
  surface (O(R)) and a nonlinear static state (DN solver).
