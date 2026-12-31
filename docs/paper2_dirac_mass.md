# Dirac mass beyond leading order: notes for paper II

Paper II (repository `rosensweig-wave-crystal`, branch `nonlinear-theta`, `manuscript/main.tex`)
states the leading-order gap Delta_up = 2 sqrt3 t sin(Theta/3) (Sec. III, Eq. gaps). It reports
the deviation of the first-order problem at finite amplitude as "linear in R with a slope
proportional to beta (about 95 beta k_c R in relative terms)". It also reports the nonlinear mass
as 2.4 times the leading-order law at chi = 0.5 (Sec. VI, six-wave reduction, Table II). This
note gives the closed form behind the first statement, checks the second with an independent
solver, and proposes text.

Scripts and data in this repository:
- `scripts/kpoint_second_order.py` -> `data/kpoint_second_order.json` (O(R) problem);
- `scripts/kpoint_ring.py` -> `data/kpoint_ring_mu*.npz` (DN model, small R);
- `scripts/kpoint_gap.py` -> `data/kpoint_gap_*.npz` (DN model, forced C3v states).

## 1. The ring with a second-order bond

At second order in R two first-star pattern waves can carry a K wave a_j to a_i. Their momenta
must add up to the first-star vector G_k = a_i - a_j. Because G_1 + G_2 + G_3 = 0, the only way is
G_k = (-G_i) + (-G_j). The path therefore carries the phase -theta_i - theta_j =
theta_k - Theta: it is the winding w = -2 of Sec. VI and Table II (the second entry of s_a). The
bond of the three-site ring is then

    tau = t + s e^{-i Theta}      (common gauge phase e^{i theta_k} dropped),

with t ~ R (Eq. t of the paper) and s ~ R^2. The ring threaded by the total flux
Phi = Theta + 3 arg tau has the levels

    lambda_n = lambda_0 - 2 |tau| cos((Theta + 3 arg tau + 2 pi n)/3).

To first order in s/t:

    Delta_up  = 2 sqrt3 (t - 2 s) sin(Theta/3),
    Delta_low = 2 sqrt3 (t + 2 s) sin((pi - Theta)/3),
    singlet-doublet splitting at Theta = 0:  3 (t + s).

At Theta = pi, tau is real, so the lower pair stays exactly degenerate (as the paper finds).
s is negative, so relative to Eq. (gaps) the upper gap is enhanced by 2|s|/t and the lower gap
reduced by 2|s|/t: these are the "opposite signs for the two gaps" of Sec. III.

## 2. The first-order problem: s is the 2 kappa triplet

`bloch_matrix_hex` (M = G U/rho with G = G0 + G1, U = L + W, plane waves |m|, |n| <= 4), at
eps = 0. s is split into two parts:
- s_b, second-order perturbation through the triplet b_k = -2 a_k of length 2 kappa;
- s_dir, the direct R^2 term of the product G1 W in M.

The column "s from the levels" is the same quantity extracted from the eigenvalues as in §3.

| mu_r | beta | t/R (Eq. t) | s_b/R^2 | s_dir/R^2 | s/R^2 | s from the levels | 2|s|/t per k_c R | per beta k_c R |
|---|---|---|---|---|---|---|---|---|
| 1.5 | 0.200 | 0.2402 (0.2405) | -1.849 | -0.273 | -2.124 | -2.128 | 17.7 | 88 |
| 2 | 0.333 | 0.3409 (0.3413) | -4.853 | -0.455 | -5.313 | -5.318 | 31.2 | 94 |
| 3 | 0.500 | 0.4666 (0.4673) | -10.605 | -0.682 | -11.299 | -11.290 | 48.4 | 97 |
| 10 | 0.818 | 0.7067 (0.7078) | -27.748 | -1.117 | -28.895 | -28.717 | 81.8 | 100 |

- All other intermediate waves together contribute less than 0.2 % of s_b.
- s is large because the denominator is small: lambda_a - lambda_b = kappa L(kappa) -
  2 kappa L(2 kappa) = 0.0755 at eps = 0, since the 2 kappa triplet lies near the critical circle.
- s vanishes with beta: at beta = 0, s/R^2 = -0.006 and 2|s|/t = 0.14 k_c R. It is a magnetic
  effect, as the paper says.
- 2|s|/t = 81, 89, 94, 97, 100 beta k_c R for beta = 0.1, 0.2, 1/3, 0.5, 0.82. This is the
  paper's "about 95 beta k_c R", here as a closed formula with a weak beta dependence.
- The ring with these t and s reproduces both gaps of the full first-order problem for
  Theta = 0.3, pi/2, 2.5 at k_c R = 0.005:
  - to 0.2 % (mu_r = 1.5), 0.8 % (2) and 2 % (3), the next order;
  - Eq. (gaps) is off there by +6 to +22 % (upper gap) and -5 to -25 % (lower gap).

## 3. Full DN model, small R (lower-branch hexagons of this repository)

Here t and s are extracted from the levels. t + s comes from the Theta = 0 splitting. t - 2s
comes from the gap of a weakly forced C3v state (Theta ~ 0.01).

| mu_r | t/R | s/R^2 at k_c R ~ 0.002 | (t - 2s)/(t + s) at k_c R = 0.002 / 0.01 / 0.02 |
|---|---|---|---|
| 1.5 | 0.2407 | -2.45 | 1.05 (k_c R 0.0017) / 1.41 (0.011) / 1.94 (0.021) |
| 2 | 0.3412 | -5.68 | 1.10 / 1.69 / 3.25 |
| 3 | 0.4645 | -11.9 | 1.22 (0.0026) / 3.02 (0.012) / 10.0 (0.024) |

- t agrees with Eq. (t) to 0.1 %.
- s/R^2 is 1-15 % larger in magnitude than in the first-order problem (the O(R^2) terms of the
  full operators).
- The column is the factor between the true mass and the mass inferred from the Theta = 0
  splitting with Eq. (gaps). It exceeds 1 + 2|s|/t because t + s is itself reduced.

## 4. Nonlinear states (paper II, Sec. VI): independent check

The DN solver of this repository (`rosensweig_ld.dn`, spectral DN map; mapped Fourier-Chebyshev
DN for mu_r = 2) was used for this check. It is a different solver from the `hexcell` code of
the paper. It ran on pinned hexagons at the paper's stress-free lattice wavenumber k* at
eps = 0, with a B pressure on the first star in place of the template:

| chi | k* | k_c R | splitting of the upper doublet per Theta | paper | ratio to Eq. (gaps) at that R |
|---|---|---|---|---|---|
| 0.5 | 0.9952 | 0.0841 | 0.0559 (nmax 6; 0.0574 at k_p = k_c, nmax 4 and 6) | 0.0565 | 2.39 (paper 2.4) |
| 1 | 0.9575 | 0.164 | 0.157 (mapped, nmax 5; 0.162 at nmax 4) | 0.155 | 2.43 (paper 2.43) |

- chi = 0.5: the paper's mass is reproduced to 1 % by an independent discretisation.
- chi = 1: the two agree to 5 % at nmax 4 and to 1-2 % at nmax 5, converging towards the
  paper's value. The tall cones of mu_r = 2 converge slowly in the spectral DN.
- At chi = 1 the mapped DN has a numerical splitting of the doublet at Theta = 0 (3e-4 at
  nmax 4, 8e-4 at nmax 5, aliasing of the oversampled grid at K). The slope is therefore taken
  between Theta = 0.032 and 0.064; from the origin it would be 0.160.
- At chi = 1 the doublet is a half-and-half mixture of the two triplets (shell weights 0.54 /
  0.45). The doublet must then be identified as in the paper, as the degenerate pair of the upper
  group of the six levels, and not by its weight on the kappa shell.

How far the ring formula carries to these amplitudes:
- chi = 0.5, k_c R = 0.084: 1 + 2|s|R/t = 2.49 with the s of the first-order problem and 2.71
  with the DN s, against 2.4. That is the right size, but the expansion is marginal. The values
  of t and s fitted to the nonlinear levels are t/R = 0.43 and s/R^2 = -0.95, far from their
  small-R values.
- chi = 1, k_c R = 0.16: the estimate (about 6) fails, as the paper states for its R expansion.

The ring form itself, with t and s fitted to the Theta = 0 splitting and the small-Theta slope
and rescaled with R(Theta) (t ~ R, s ~ R^2), reproduces the gap of the forced DN states:
- to 1-3 % up to Theta = 0.86 (mu_r = 1.5, k_c R = 0.084);
- to 7 % at Theta = 0.87 (mu_r = 2, k_c R = 0.133).

## 5. Proposed changes to the manuscript

(a) Sec. III, replace the sentence "The deviation at finite amplitude is linear in R ... is lost
at the next order." with:

> The deviation at finite amplitude has a simple origin. At second order two pattern waves can
> carry a wave $\bm K_b$ to $\bm K_a$; since $\bm G_1+\bm G_2+\bm G_3=0$ the only pair is
> $-\bm G_i-\bm G_j=\bm G_k$, and the path carries the phase $\theta_k-\Th$. The bond of the ring
> becomes $\tau=t+s\,e^{-i\Th}$ with $s\propto R^2$, the levels are
> $\lam_n=\lam_0-2|\tau|\cos[(\Th+3\arg\tau+2\pi n)/3]$, and to first order in $s$
> \begin{equation}
> \Delta_{\rm up}=2\sqrt3\,(t-2s)\sin\frac{\Th}{3},\qquad
> \Delta_{\rm low}=2\sqrt3\,(t+2s)\sin\frac{\pi-\Th}{3},
> \label{eq:gaps2}
> \end{equation}
> while the splitting at $\Th=0$ is $3(t+s)$. The second-order bond is dominated (by about 90%)
> by the path through the triplet of length $2\kappa$, which lies close to the critical circle:
> its denominator $\kappa L(\kappa)-2\kappa L(2\kappa)$ is $0.076$ at $\eps=0$. The rest is the
> direct second-order term of the kinetic operator acting on the magnetic vertex. At $\eps=0$,
> $s/R^2=-2.12$, $-5.31$, and $-11.3$ for $\mu_r=1.5$, $2$, and $3$, so that the relative
> corrections $\mp2|s|/t$ of the two gaps are $88$, $94$, and $97\,\beta\,\kc R$; $s$ vanishes
> with $\beta$. Equation~\eqref{eq:gaps2} reproduces both gaps of the first-order problem at
> $\kc R=0.005$ to $0.2$--$2\%$, where Eq.~\eqref{eq:gaps} is off by up to $22\%$. The relation
> $\Delta_{\rm low}(\Th)=\Delta_{\rm up}(\pi-\Th)$ is lost at this order, and the lower pair
> remains degenerate at $\Th=\pi$ because $\tau$ is then real.

(b) Sec. VI, after "Eq. (gaps) is its first term, the single path w = 1 of s_a", add:

> Its second term, the path $w=-2$ of $s_a$, is the bond $s$ of Eq.~\eqref{eq:gaps2}. Eliminating
> the second triplet from the six-wave problem to second order gives back the ring of
> Sec.~\ref{sec:mass}, and with the values of $t$ and $s$ of the first-order problem
> Eq.~\eqref{eq:gaps2} gives $2.5$ times the leading-order mass at $\kc R=0.084$, against $2.4$.
> The agreement is of the right size but not quantitative, since the expansion in $R$ is
> marginal at $\chi=0.5$ and fails at $\chi=1$.

(c) Sec. VI or App. C, independent check:

> An independent solver (a spectral Dirichlet-Neumann formulation, Ref.~\cite{paperI}) with a
> pressure of the same symmetry gives $0.0559$ for $\chi=0.5$ and $0.157$ for $\chi=1$ at the
> same lattice and field.

(d) Discussion, "What to measure", add after "is predicted without a free parameter":

> The singlet-doublet splitting of the levels at $K$ for $\Th=0$ is $3(t+s)$, not $3t$. A
> coupling inferred from it underestimates the mass by $(t-2s)/(t+s)$, a factor of $1.7$ on the
> nonlinear state with $\chi=0.5$. Conversely, the splitting at $\Th=0$ and the mass together
> measure both $t$ and $s$.

The abstract and the conclusion speak of "leading order" and "on nonlinear equilibria we find
the mass larger, by the mixing of a second triplet that carries a phase of the same sign".
Both stand: the s bond is that mixing at second order.

## 6. Open

- An analytic expression for s_b in terms of the vertex functions:
  s_b R^2 = - m_{a b} m_{b a'} / (lambda_a - lambda_b) with m_{kk'} = |k| W_{kk'} + (k.k' - |k||k'|) L(|k'|).
  The numbers above are evaluated from this formula on the matrix; a closed form in kappa, L
  and beta is straightforward but not written out here.
