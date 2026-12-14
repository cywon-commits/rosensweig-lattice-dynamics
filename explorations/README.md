# Explorations: self-consistent cycle and axisymmetric cells

Self-contained exploratory codes (numpy/scipy; a few use sympy/mpmath) that led to the
nonlinear static solver `src/rosensweig_ld/hexcell.py`. Each folder runs on its own
(`cd` into it; imports are local). Results are stored next to the code as JSON, with the
figure made from them. Findings are summarised in `notes/self_consistent_cycle.md` and
`notes/symmetry_elasticity.md`.

Units: l_c = sqrt(sigma/rho g) = 1, pressure sqrt(rho g sigma) = 1, mu0 = 1, linear
magnetization mu = 1 + chi, Lambda = chi/(2 + chi). Field parameter r = M/M_c with
M_c^2 = 2(1 + 1/mu); eps = r^2 - 1 is the package's eps.

| Folder | Contents | Main result |
| --- | --- | --- |
| `cycle_2d/` | 2D periodic Nystrom BEM + Newton shape solve; field -> shape -> M -> field cycle | contraction rate (M/M_c)^2 (physical stability = convergence); sub/supercritical branches; Picard-only hysteresis; pinning in a non-uniform field |
| `weakly_nonlinear/` | quadratic kernel, triad and cubic cross-coupling h(theta), hexagon fold | gamma = (3/4)Lambda(1+eps), g = 5/16 - Lambda^2, closed form h(theta), eps_F(Lambda) |
| `ws_cell_3d/` | axisymmetric Wigner-Seitz cell (Fourier-Bessel x Chebyshev, exact DtN) | hysteresis width 1 - M_F/M_c vs chi |
| `magnet_spike_3d/` | single spike over a dipole magnet in a wide dish | jump/collapse hysteresis shrinking with bias (side result; known phenomenon) |
| `elastic_ws/` | energy path integral, Maxwell points, bulk modulus in the WS cell | magnetic pressure is the exact variation of the energy; B below the leading-order estimate at large chi |
