# Ridge crystal = 2D smectic of surface waves (plan stage 3, item 3)

Code `src/rosensweig_ld/toy_ridge.py`, run `scripts/toy_ridge_phonons.py`, data `data/toy_ridge/`,
test `tests/test_toy_ridge.py`. Units rho = g = sigma = 1.

## Symmetry

A ridge pattern zeta_0(x) keeps translations along y and breaks those along x: one phase u
(displacement along x), one Goldstone branch. Rotation invariance acts on u: a uniform tilt
u = theta y costs nothing, so (d_y u) can enter only through the rotation-invariant strain
d_x u - (d_y u)^2/2. The phase energy is that of a smectic,

    f = 1/2 B (d_x u)^2 + 1/2 T (d_y u)^2 + 1/2 K (d_y^2 u)^2,

with the tension T vanishing at the stress-free wavenumber.

## Leading order (zeta_0 = 2R cos(k x))

- Across: delta k = -k d_x u gives B = L''(k) k^2 R^2 = 2 sigma k^2 R^2. The flow sits at k, so
  m = 2 rho k^2 R^2 / G0(k) -> 2 rho k R^2, and c^2 = B/m = L'' G0/(2 rho) = sigma k/rho.
  R^2 cancels again; c^2 is 4 times the hexagon c_T^2 and 4/3 times its c_L^2.
- Along: a mode e^{i qy y} has wavevectors (+-k, qy), |k'| = k + qy^2/(2k), so
  omega^2 = G0 L'' (qy^2/2k)^2 / (2 rho) = qy^4 / (4 k)  (deep layer), i.e. K = B/(4 k^2):
  penetration length 1/(2k).
- Off the stress-free wavenumber the tilt changes |k'| = k (1 + (d_y u)^2/2), so
  T = k f'(k) (f: static free energy per area), omega_y^2 = (T/m) qy^2 + qy^4/(4k).
  Dilated ridges (f' < 0) have omega_y^2 < 0 at small qy: the zigzag instability.
  To leading order T/m = L'(k)/2, independent of the amplitude.
- Overdamped (d_t zeta = -Gamma dF/dzeta): rate = Gamma L''/2 (qx^2 + qy^4/(4k^2)), the
  Newell-Whitehead-Segel phase operator with xi^2 = Gamma L''/2.

## Toy-model check (stress-free kp*, g4 = 1)

| eps, gam | k_c R | c^2/kp | B | m | omega_y^2 / (qy^4/4kp) |
|---|---|---|---|---|---|
| 0.01, 0 | 0.082 | 0.99992 | 0.99993 | 1.00001 | 1.00001 |
| 0.02, 0 | 0.116 | 0.99969 | 0.99972 | 1.00003 | 0.99999 |
| 0.04, 0 | 0.165 | 0.99886 | 0.99898 | 1.00012 | 0.99998 |
| 0.02, 0.1 | 0.117 | 0.99816 | 0.99843 | 1.00026 | 0.99962 |

(ratios to the leading-order predictions; across at qx = 0.002, along at qy = 0.02.)
The deviation of c^2 grows roughly as R^4, far less than for the hexagon at equal R,
because the ridge has no soft E2-like amplitude mode near it.

Tension (eps = 0.02, gam = 0): intercept of omega_y^2/qy^2 at kp* +- 0.01, 0.02 equals
k f'(k)/m to 5e-4 and is 1e-9 at kp*; ridges dilated by 1-2 % are zigzag unstable.

Relaxational, Gamma = 1: rate/qx^2 = 0.9999 and rate/(qy^4/4kp^2) = 0.9998 at small q.

The viscous result (notes/toy_model_and_viscous_crossover.md) carries over: the ridge
phonon obeys the same universal equation with c^2 = sigma k_c/rho.
