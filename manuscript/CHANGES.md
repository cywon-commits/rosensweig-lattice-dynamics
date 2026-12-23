# Manuscript change log (Paper I)

## 2026-12-23: source check of the references (stage W7)

Read in full (arXiv versions): Friedrichs & Engel 2001 (nlin/0102004, all sections except Eqs.
(3)-(15) and (23)-(27)), Echebarria & Perez-Garcia 1998 (patt-sol/9805007), Goldman et al. 2003
(nlin/0210023), Boyer & Falcon 2009 (0909.3504), Zubarev & Zubareva 2001 (physics/0408112),
Richter & Barashenkov 2005 (nlin/0504009). Abstract only: Bohlius et al. 2011. Not accessible
from here (paywall or blocked): Cowley & Rosensweig 1967, Gailitis 1977, Zakharov 1968, Craig &
Sulem 1993, Newell & Whitehead 1969, Segel 1969, Lauzeral et al. 1993, Sushchik & Tsimring 1994,
Gollwitzer et al. 2007, Lamb.

| Statement in the manuscript | Source | Result |
|---|---|---|
| eta = chi/(chi+2) = beta; cubic coefficient gamma_inf = (3/4) eta k^2 (so Gamma = 3 beta A_m k^2 for A = 2R); eps = (H/H_c)^2 - 1 | F&E Eqs. (15), (29), (30a) | confirmed; wording changed from "quadratic coefficient of the amplitude equations" to "cubic coefficient of the energy" |
| hexagons subcritical; quartic coefficient of hexagons negative above chi = 1.05 | F&E Sec. IV | confirmed |
| stress-free wave number below k_c, decreasing with the field | F&E Sec. VI | confirmed (their result to fourth order) |
| phase equation of hexagons, D_perp = 1/4, D_par = 3/4 at the critical wave number | E&P Eqs. (10)-(13) | confirmed |
| longitudinal phase instability of hexagons near threshold | E&P (text after Eq. (15), citing Lauzeral et al., Hoyle, Sushchik & Tsimring) | confirmed through E&P; Lauzeral and Sushchik not read |
| square granular pattern: transverse modes, dispersion relation, harmonic lattice model | Goldman et al. | confirmed; sentence made more precise |
| spike lattice melts | Boyer & Falcon | confirmed; horizontal vibration, Lindemann ratio 0.14, hexatic-like phase; no model of lattice dynamics in the paper |
| conducting liquid: H3 = (E^2/8 pi rho) int eta [(grad eta)^2 - (k eta)^2], triad term -3 g k_0 (A1 A2 A3 + c.c.) | Zubarev & Zubareva Sec. III-IV | confirmed |
| eta and psi canonically conjugate (Zakharov) | stated in Zubarev & Zubareva with reference to Zakharov 1968 | confirmed indirectly |
| localized spikes in the hysteretic range | Richter & Barashenkov | confirmed |
| dispersion relation and critical field (Cowley & Rosensweig) | quoted in Richter & Barashenkov Eq. (2) and in F&E | confirmed indirectly; A_m = mu_0 mu_r M^2/(mu_r+1) agrees with their Eq. (2) if their H is the field in the fluid |
| amplitude equation from the hydrodynamic equations | Bohlius et al., abstract | abstract level only; sentence reduced to what the abstract says |

Changes made because of the sources:
1. Sec. VI: Eq. (soft) is now presented as the conservative counterpart of the phase diffusion
   constants of Echebarria and Perez-Garcia, whose Eqs. (12), (13) have the same structure (a term
   in 1/u for both constants, a further term in 1/v for the longitudinal one, u and v being the
   stiffnesses of the amplitude doublet and of the breathing mode). The selection rule is
   therefore not new for dissipative hexagons; what this paper adds is the inertial form, the
   statement in terms of representations, and the test in the full ferrofluid problem.
2. Sec. VI and Discussion: the sentence that g_A could not be given in closed form because the
   quartic coefficient off k_c is unknown was wrong as a statement about the literature: F&E
   Eq. (30) gives the k-dependence of the quartic coefficients for the deep layer (valid for
   mu_r < 2.05). The text now says so.
3. Sec. IV: Richter and Barashenkov used a conservative Swift-Hohenberg equation as a qualitative
   model of the ferrofluid surface; cited where the toy model is introduced.
4. Sec. II: explicit A_m and the definition eps = (H/H_c)^2 - 1.
5. Discussion: the example fluid is now that of Boyer and Falcon (rho 1324 kg/m^3, sigma 0.059
   N/m, chi 0.69, water-like viscosity, depth 2 cm) instead of round illustrative values; pinned
   lattice identified as the usual experimental case (F&E, reporting Abou et al.); new paragraph
   on what is and is not known about the stability of hexagons (F&E: unstable to squares at onset
   above chi = 0.56 within the fourth-order theory; experiments see hexagons at mu_r = 3.2 and
   chi = 0.69); measured saddle node eps_sn = -0.20 for mu_r = 3.2 in a 3 mm dish (R&B).

New calculation, reported and NOT yet in the manuscript (N6): with d^2f/dR dk taken from F&E
Eq. (30), the coupling g_A^2 at the nine stress-free states of mu_r = 1.5 is 7e-6 ... 6e-4 (4 % of
the cubic-vertex-only value at the state nearest the saddle node). A fit
c_L^2 = a + a_1 R - s g_A^2/omega_A1^2 with the measured omega_A1 gives s = 1.006 (residual 1.0e-3;
6.5e-3 without the term); the same fit for c_T^2 gives s = -0.03. Caveat: the fourth-order energy
itself puts the saddle node of mu_r = 1.5 at eps = -0.0081, R = 0.054 (numerics: -0.0070, 0.044),
so it is not accurate there; for mu_r = 1.3 there are only four states and none near the fold.

Still to be checked by the author against the originals: Cowley & Rosensweig (expression of
A_m), Craig & Sulem (series of the DN operator), Lamb (viscous dispersion relation, edition and
section), Gollwitzer et al. (the sentence in the Introduction rests on the title), Lauzeral et
al., Sushchik & Tsimring, Newell & Whitehead, Segel, Gailitis, Zakharov.

## 2026-12-21 (third entry): abstract, introduction, discussion, conclusion (stage W4)

Written: abstract (contains the confirmed key sentence), Sec. I Introduction, Sec. VIII
Discussion (what can be measured; why the simple model works; range of validity; open points),
Sec. IX Conclusion. Title kept: "Lattice dynamics of the Rosensweig spike crystal".
Fig. 2(a): the cell-solver state of mu_r = 3 is no longer drawn; Sec. IV, V and Appendix C say so.
New references (Crossref records, no notices): Goldman et al., PRL 90, 104302 (2003); Boyer and
Falcon, PRL 103, 144501 (2009).

Points for the author to check:
- Physical estimates in the Discussion use rho = 1.2e3 kg/m^3, sigma = 0.03 N/m and viscosities
  of 5 and 20 mPa s as round illustrative values, not a specific commercial fluid.
- Introduction: the sentences on Goldman et al. (square pattern, particle-lattice description),
  on Boyer and Falcon (melting of the spike lattice), on Richter and Barashenkov (localized
  spikes), on Gollwitzer et al. and on Bohlius et al. rest on titles, abstracts and earlier notes;
  these papers were not re-read in full for this draft. "To our knowledge the phonons of the spike
  lattice have not been derived" rests on the search of 2026-12-12 (arXiv and open web).
- The companion paper is mentioned twice without a reference.
- Acknowledgments and funding are the only remaining placeholder.

## 2026-12-21 (second entry): appendices (stage W3b)

Written: Appendix A (transmission problem, cubic energy = beta x conductor form, checks, relation
to the conducting-liquid and ferrofluid literature), Appendix B (toy model: Table III,
relaxational dynamics, derivation of the strain-amplitude formula), Appendix C (resolutions,
convergence, cross-checks), Appendix D (ridge patterns as a 2D smectic).
Changed in Sec. V: the softening of the shear modulus is now quoted for mu_r = 2 at the critical
field (11 % below leading order, c_T 3.5 % below), not for mu_r = 3 (26 %), whose translation
mode is not converged in the cell solver. Legend of Fig. 2: "collocation" instead of "real space".

Points for the author to check:
- Appendix A gives the transmission problem, the result and its checks, not the full
  second-order algebra. If the algebra should be printed, it has to be taken from the derivation
  notes.
- The cell-solver state of mu_r = 3 is still drawn in Fig. 2(a) (square at k_c R = 0.26); the text
  says its speeds are not used. Remove the symbol, or keep it as shown?
- Remaining placeholders: abstract, introduction, discussion, conclusion, acknowledgments (W4).

## 2026-12-21: first draft of the body (stage W3)

Written: Sec. II Model and symmetries, III Phase elasticity and phase inertia, IV Methods,
V The nonlinear crystal, VI Optical modes and the saddle node, VII Viscous damping; Table I
(speeds), Table II (symmetry -> consequence); captions of Figs. 1-7 in the text.
Placeholders (marked [W4] / [W3b] in the PDF): abstract, introduction, discussion, conclusion,
acknowledgments; Appendices A-D (text), Table III.

Decisions applied (confirmed by the author on 2026-12-21):
- C5 split into C5a (selection rule and Eq. (soft), verb "show"/derived) and C5b (numbers per
  mu_r, verb "find").
- Fig. 6 is the toy-model test of the strain-amplitude formula; the leading-order check goes to
  Table III (Appendix B).
- Fig. 2: stress-free mu_r = 3 states and the mu_r = 2 states near the saddle node added; new
  panel (b), c^2 against 1/omega_A1^2 for mu_r = 2.

Points for the author to check:
1. Author list and affiliation are taken as a single author; title is provisional.
2. Notation fixed in this draft: R (first-shell amplitude), k (lattice wave number), k* (stress
   free), G_0 (flat DN multiplier), m (phase inertia), g_A, g_E (coupling constants), kappa_A,
   kappa_E, Gamma = 3 beta A_m k^2 (cubic coefficient of the regular hexagon, f = ... - Gamma R^3).
3. Sec. II says only that A_m grows with the square of the magnetization; the explicit expression
   in terms of M and mu_r is left out until checked against Cowley and Rosensweig.
4. "Collocation cell solver" replaces "real-space cell solver" (it is a symmetry-reduced
   collocation code with Chebyshev layers); the legend of Fig. 2 still says "real space".
5. The sentence that the shear modulus is up to 26 % below leading order while c_T changes much
   less rests on the cell-solver table for mu_r = 3 at eps = 0, the state whose translation mode
   is not converged; consider quoting mu_r = 2 (11 %) instead.
6. Viscous response of the flat layer is cited to Lamb's book; edition and section not checked.
7. References: 15 entries generated from Crossref records (DOI, title, first author, year match;
   no retraction or correction notices). They were not re-read in full for this draft. Kuznetsov
   and Spektor 1976 is not cited (no DOI found). arXiv-only items are not yet in refs.bib.

Not done in this stage: compilation with REVTeX 4.2 (the class is not installed in the workspace;
the text was compiled with a stand-in article class to check equations, labels and citations: no
errors, no undefined references). Page layout, figure placement and column widths are therefore
unchecked (stage W8).
