# Manuscript change log (Paper I)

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
