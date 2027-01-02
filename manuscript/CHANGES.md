# Manuscript change log (Paper I)

Working rule (author, 2026-12-23): Paper I is edited from one chat only (the one that wrote
stages W1-W8). Other chats do not commit to `manuscript/`; an adversarial review (R5) delivers
comments, not commits.

## 2027-01-02 (seventh entry): author decisions on the open items of the sixth entry

- Abstract: "for relative permeabilities up to 3" added to the 10 % statement; the viscous sentence
  now says "at leading order". Conclusion: "at leading order in the amplitude" for the viscous equation.
- Sec. VI: eps_sn = -0.46 at mu_r = 10 (proposal A-5). Discussion: shift of the saddle node with the
  depth, -0.0070 to -0.0147 at k_c h = 0.5 for mu_r = 1.5 (proposal C-3).
- Fig. 2 unchanged: no mu_r = 10 points (proposal A-4 declined).

## 2027-01-02 (sixth entry): revision proposal applied (mu_r = 10, finite depth, viscosity, Bloch checks)

Source: `docs/paper1_revision_proposal.md` on branch `claude/loving-albattani-fp5hcu` (reviewed
there, section K); results of that branch up to commit `859a819`. Its data files are copied to
`data/` here; the scripts stay on that branch.

- Methods: mu_r = 10 added (pinned lattice only); stress (Hellmann-Feynman) route for its elastic
  constants.
- Sec. V: Table II row and a passage for mu_r = 10. The low speeds are stated next to the large
  stress, without a causal claim.
- Sec. VII: the viscous problem on nonlinear ferrofluid states. Instead of the fitted factor 1.5 of
  the proposal the text has the closed form a = (rho/(m k_c^2)) sum |G| |t_G|^2, Eq. (arate): in the
  one-mode equation dZ -> -2 i rho nu k omega for small and -4 i rho nu k omega for large omega, so
  both limits are the universal equation with nu k_c^2 -> a nu k_c^2. Values a = 1.006, 1.026, 1.505
  (k_c R = 0.055, 0.085, 0.256); merging point of the one-mode equation Q_c = 0.769, 0.782, 1.068
  (script `viscous_effective_rate.py` on the source branch, `data/viscous_effective_rate.json`).
- Discussion: finite depth computed (was "not computed"); c_L/c_T for shallow layers; factor a for
  tall spikes; mu_r = 10 in "larger permeability" and in the open points; M and K of mu_r = 3 in the
  stability paragraph.
- Appendix C: meshes, mesh checks and limits of the mu_r = 10 speeds; Bloch cross-check at mu_r = 3.
- Mesh check asked for in section K before the eps = -0.400 values could be used: (n, p) = (16, 2.2)
  gives c_T = 0.3551, c_L = 0.2800 against 0.3561, 0.2793 at (20, 2.2), i.e. 0.3 %
  (`data/bem_speed_mesh_check_mu10_eps-0.4.jsonl`). A run at (24, 2.2) was stopped unfinished.
- Scope sentences made consistent with the mu_r = 10 row: Discussion (departures from field
  independence, range of validity) and Conclusion now say "up to 3" for the 10 % statement.
- outline.md: C7, C11 updated, C12 added, N5 done.
- Not applied, left to the author: the viscous sentences of the abstract and the conclusion ("obey
  one parameter-free equation" holds at small amplitude); optional items A-4 (mu_r = 10 points in
  Fig. 2), A-5 and C-3 of the proposal.

## 2026-12-23 (fifth entry): consistency, figures on the compiled pages, style

Consistency after the narrowing of the claim (stiffness mechanism credited to Domino et al. and to
the dissipative phase equation): abstract and conclusion checked against Secs. III-VII; the
conclusion now says "find the speeds within about 10 % of these values" (verb of the numerical
grade) instead of "confirm this". Claims table of outline.md updated (C2a, C2b, C3, C5a).
Text against tables: Fig. 5 caption k_c R = 0.034 (was 0.033; Table III); caption of Table II says
that the stress-free branch extends below the pinned saddle node (its eps range starts at
-0.0308, eps_sn = -0.0304); "about" added to the phonon frequencies at q = k_c/2 (linear
dispersion used close to the zone boundary).
Methods: "Each code reproduces the flat spectrum and the cubic coefficient" was more than was
tested; now: the spectral code does, the other two are validated against it on common states.
Figures on the compiled pages (100 % size): all seven read; Fig. 2 moved to the end of Sec. III,
where it is first cited (now on the same page); labels of Figs. 6 and 7 changed from k_p to k, the
symbol of the text; Table I reworded so that no cell breaks inside a word.
Header comments of main.tex updated; title no longer marked provisional.

Not obtained: Gollwitzer et al. 2007 (not on arXiv, publisher page not readable from here), Lamb,
Lauzeral et al., Sushchik & Tsimring, Newell & Whitehead, Segel. What the text takes from them:
Gollwitzer - one clause of the Introduction (title level); Lamb - the viscous response used in
Sec. VII (its limits nu -> 0 and weak damping were checked by hand, and the resulting equation
against 82 numerical roots); Lauzeral, Sushchik - attributions that Echebarria & Perez-Garcia
confirm; Newell & Whitehead, Segel - the name of the equation in Appendix D.

Left for the author: acknowledgments and funding; reference for the companion paper; author list.

## 2026-12-23 (fourth entry): sentence on g_A from the fourth-order energy (N6)

Sec. VI, after the paragraph on the fourth-order expansion: for mu_r = 1.5, g_A evaluated from the
energy of Friedrichs and Engel, Eq. (30), at the nine computed stress-free states; fit
c_L^2 = a + a_1 R - s g_A^2/omega_A1^2 gives s = 1.01 (c_T^2: s = -0.03), with the caveat that the
fourth-order energy puts the saddle node at eps = -0.0081 instead of -0.0070. Approved by the
author on 2026-12-23. `manuscript/main.pdf` is the REVTeX 4.2 build of this state (13 pages, no
errors, no undefined references, no overfull boxes).
Note: this entry and the W8 entry below were written by two sessions working on the branch at the
same time; the layout fixes kept are those of the W8 entry.

## 2026-12-23 (third entry): typeset with REVTeX 4.2 (stage W8)

Compiled with the REVTeX 4.2 distribution of 2023-05-30 supplied by the author (class, .rtx and
.bst files copied next to a copy of the manuscript; pdflatex and bibtex with shell escape off).
Result: 13 pages, no errors, no undefined references or citations, no overfull boxes.

Changes made for the layout:
- Table I: paragraph columns (was 96 pt wider than the column); float position [t] instead of
  [b], which REVTeX could not place.
- Table II: the three stress-free states of mu_r = 3 are three rows (the table was 18 pt too wide).
- Table III: \squeezetable.
- Eq. (B1 mode): "(k = k_c, deep layer)" moved from the equation to the text. Universal viscous
  equation: definitions of Omega and Q on a second line.
- Fig. 7 moved to the start of Appendix D so that it no longer follows the reference list.
- refs.bib: author names of Gollwitzer et al. in normal case (the Crossref record has capitals).

Not checked: the class files are not in the repository; figure widths are those of the PDF
figures (no scaling).

## 2026-12-23 (second entry): originals of six references read; prior work on Faraday lattices

Read in full from the publishers' PDFs supplied by the author: Cowley & Rosensweig 1967,
Gailitis 1977, Zakharov 1968, Shani, Cohen & Fineberg 2010, Friedrich et al. 2011 (not cited in
this paper). Craig & Sulem 1993 is a scan without text layer: pp. 73-76 (through Eq. (2.14) and
the remarks) were read as images, pp. 77-83 (numerical examples) were not. Domino et al. 2016 was
read in full as arXiv:1601.08024 on 2026-12-21.

| Statement in the manuscript | Source | Result |
|---|---|---|
| L(k) = rho g + sigma k^2 - A_m k, k_c = sqrt(rho g/sigma), A_m = mu_0 mu_r M^2/(mu_r+1) | C&R Eqs. (20)-(22): mu_0 M_0^2/(1+1/r) = g drho/k + kT | confirmed (r = mu_r for a linear law); item 3 of the 2026-12-21 list is closed |
| nonlinear magnetization | C&R Eqs. (2), (3), (10): r = sqrt(mu-hat mu)/mu_0, mu-hat = dB/dH, mu = B_0/H_0 | new sentence in the Discussion |
| hexagons selected by energy minimization, subcritical | Gailitis Secs. 2-4 | confirmed |
| cubic coefficient Gamma = 3 beta A_m k^2 | Gailitis Eq. (10b): gamma = (3/4)(mu-1)/(mu+1), amplitudes a = 2R, energy in units of sigma, B_0 = B_c | identical at k = k_c, eps = 0 (6 beta R^3 both ways); cited in Appendix A |
| quartic coefficients at k_c (derivation notes: g = 5/16 - beta^2, h(120 deg) = [12 sqrt3 - 15 + (2 - 37 sqrt3) beta^2]/16) | Gailitis Eqs. (10a), (10d): beta(0) = 5/16 - beta^2, beta(120 deg) = -15/32 + (3/8) sqrt3 + beta^2 (1/16 - (37/32) sqrt3) | identical (h = 2 beta(120 deg)), including the beta^2 terms; cited in Sec. VI next to F&E |
| zeta and psi canonically conjugate | Zakharov Eq. (1.6) | confirmed directly |
| series of the DN operator | Craig & Sulem Eq. (2.14), Remark (ii) | G_1 confirmed for a one-dimensional surface; the two-dimensional case is only stated to follow from the same recursion. Sec. IV now says so |

Changes made:
1. Introduction: Domino et al. 2016 (transverse waves of the Faraday square lattice; shear modulus
   from surface tension and excess area, areal mass from the mean amplitude, second constant
   open) and Shani et al. 2010 (damped transverse lattice waves whose speed does not depend on
   the driving) are now described as the nearest prior work. New paragraph stating what is
   different here: a static equilibrium of a Hamiltonian system, both elastic constants from the
   energy, inertia from the kinetic energy of the flow. The stiffness mechanism is credited to
   Domino et al.; the claim of the paper is narrowed accordingly.
2. Sec. III A: new Eq. (area), mu = (3/4) sigma k^2 R^2 = (1/4) sigma x (excess area per area),
   with the statement that gravity and field drop out because they are of lower order in k.
3. Sec. III C: one sentence relating the particle-picture mass to the areal mass of Domino et al.
4. Sec. IV: Craig-Sulem series, one- versus two-dimensional surface.
5. Sec. VI: Gailitis cited for the fourth-order energy at k_c.
6. Discussion: Faraday measurements (4.60 cm/s measured, 4.84 +- 0.63 estimated; speed independent
   of driving) as the existing counterpart of the proposed measurement; nonlinear magnetization
   law changes A_m but not L'' (C&R).
7. Appendix A: cubic coefficient compared with Gailitis as well.
8. refs.bib: domino2016, shani2010.

Points for the author to check:
- The description of Domino et al. (wording of "excess surface area" and "areal mass given by the
  mean amplitude", and the two speeds) follows my reading of the arXiv version, not the
  published one.
- Shani et al. give the speed as 0.6 lattice spacings per period and call the waves overdamped
  (decay length 3-6 spacings); the Introduction says "decay within a few lattice spacings".
- An explicit reference for the DN series on a two-dimensional surface is still missing; I have
  not verified a candidate and added none.
- Still not read: Newell & Whitehead, Segel, Lauzeral et al., Sushchik & Tsimring, Gollwitzer et
  al., Lamb; Bohlius et al. at abstract level.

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

New calculation (N6; added to Sec. VI later the same day, see the fourth entry): with d^2f/dR dk taken from F&E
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
