# Continuum crystal versus "cone = particle with a pair potential" (plan stage 3, item 4)

Script `scripts/toy_particle_contrast.py`, data `data/toy_model/particle_contrast.csv`,
test `tests/test_particle_contrast.py`. Units rho = g = sigma = 1.

## What does not distinguish them

A triangular lattice of point particles with central pair forces has lambda = mu (Cauchy),
2D Poisson ratio 1/3 and c_L = sqrt3 c_T. The continuum crystal has the same, because its
elastic energy depends only on the lengths of the three reciprocal vectors ("central
springs in reciprocal space"). If the pair potential is fitted to the static stiffness,
the two pictures share all static elasticity. They differ in inertia and in the number of
low-lying bands.

## 1. Inertia: phase mass versus material mass

Continuum: a phonon shifts the pattern, d_t zeta = -u' . grad zeta_0. The flow that does this
is a potential flow on |k| = k_p, with kinetic energy 1/2 rho <psi G0 psi>, so

    m = rho <|d_x zeta_0|^2> / G0(k_p) = 3 rho k_p R^2      (deep layer).

The fluid does not travel with the cone. With psi_G = d_t zeta_G / |k|, the rms horizontal
fluid speed at the surface is <|grad_h psi|^2>^{1/2} = <|u_hat . grad zeta_0|^2>^{1/2} |u'|, so

    v_fluid / v_pattern = sqrt(3) k_p R    (<< 1 near onset).

Particle picture: each cone is a body carrying its own fluid, M = rho a R A_cell with
a = <max(zeta_0, 0)>/R = O(1) (a = 1.03 for the leading-order hexagon). With the same mu,

    c_part^2 / c^2 = m / (rho a R) = 3 k_p R / a.

So the particle model gives c ~ R^{1/2}, vanishing at onset and rising with the field, where
the continuum gives c independent of R (and of the field, deep layer). Any material-mass
definition (above the mean level, above the troughs) is linear in R, so the conclusion does
not depend on how a "cone" is cut out. A particle model with the correct added mass
of the moving bump would be the continuum model again: the added mass is the phase mass.

## 2. Mode counting (symmetry)

One point particle per cell has 2 in-plane acoustic branches; a rigid body adds at most a
vertical "bobbing" branch. The continuum has, at each q, the 6 states of the critical circle:
at Gamma A1 + E2 + E1 + B (C6v characters), i.e. 2 acoustic + 4 optical pattern bands,
including the E2 amplitude-shape mode and the B triad-phase mode. E2 and B have no
analogue for structureless particles.

## Toy-model check

Hexagon at the stress-free kp*, gam = 0.1, g4 = 1, q = 0.005 along Gamma-M (T and L agree):

| k_c R | m / (3 rho kp R^2) | a | c_part^2 / c^2 (pred 3kR/a) | v_fluid / v_pattern (pred sqrt3 kR) |
|---|---|---|---|---|
| 0.034 | 1.0000 | 1.034 | 0.0975 (0.0975) | 0.0582 (0.0582) |
| 0.044 | 1.0002 | 1.036 | 0.129 (0.129) | 0.0773 (0.0773) |
| 0.060 | 1.0008 | 1.040 | 0.176 (0.176) | 0.106 (0.106) |
| 0.073 | 1.0020 | 1.044 | 0.215 (0.214) | 0.129 (0.129) |

The phase mass scales as R^2 (test: exponent 2.00 after removing the kp factor); the
material mass as R. A particle model with the same stiffness would carry sound 3-5 times
slower here and make it grow as R^{1/2}.

## Experimental discriminants

1. c versus field at fixed depth (deep layer): flat (continuum) versus rising as
   R^{1/2} (particle). For k_c R = 0.1-0.3, c_part^2/c^2 = 3kR/a = 0.29-0.87 at leading order.
2. Tracers in the surface during a lattice wave: fluid speed / cone speed = sqrt3 k_c R,
   0.17-0.52 for k_c R = 0.1-0.3 (continuum), versus about 1 (particle).
3. Optical pattern modes E2 and B (and the 6 low bands at K) exist only in the continuum.

The strongly nonlinear crystal (branch claude/loving-albattani-fp5hcu: c_T changes by
2-5 % from chi = 0.5 to 2 while the spike height grows several-fold) sits on the
continuum side; a particle model would have changed c by a factor of order 2 there. That
comparison is rough: the particle mass was not computed from those nonlinear shapes.
