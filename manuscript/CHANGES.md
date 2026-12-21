# Manuscript change log (Paper I)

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
