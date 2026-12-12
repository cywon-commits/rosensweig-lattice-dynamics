"""Full hydro-magnetic model on the spectral cell (dn.py): the DN series, the finite-mu
magnetostatics, the exact linearisation by Bloch duals, and the static hexagon.

Each check ties the new code to something established independently:
the exact Neumann data of a harmonic function, the Rayleigh-collocation transmission
problem (transmission.py), the flat dispersion, and the O(R) analytic results
(1D Bragg gap, K-point Dirac levels, triad-phase mode (I-6))."""

import numpy as np
import pytest

from rosensweig_ld import (gap_1d_prediction, dirac_levels_prediction, t_K_prediction,
                           beta, L)
from rosensweig_ld.lattice import HexCell
from rosensweig_ld.dn import DNModel, Ctx, Dual, dn_apply
from rosensweig_ld.static import HexSolver, StaticState
from rosensweig_ld.bloch import bloch_eigs, gamma_pattern_modes
from rosensweig_ld.transmission import traction_collocation


@pytest.fixture(params=["series", "mapped"])
def dn(request):
    return request.param


@pytest.fixture(scope="module")
def cell5():
    return HexCell(nmax=5)


def hex_coeffs(cell, R, theta=(0.0, 0.0, 0.0)):
    c = np.zeros(cell.K, complex)
    for mn, th in zip(((1, 0), (0, 1), (-1, -1)), theta):
        c[cell.pos[mn]] = R * np.exp(1j * th)
        c[cell.pos[(-mn[0], -mn[1])]] = R * np.exp(-1j * th)
    return c


@pytest.mark.parametrize("q", [(0.0, 0.0), (0.13, 0.21)])
def test_dn_series_exact_harmonic(q):
    # phi = exp(i k.x + |k| z): G psi = (|k| - i k.grad zeta) phi on z = zeta
    cell = HexCell(nmax=6)
    c = hex_coeffs(cell, 0.05)
    c[np.isclose(cell.Gnorm, np.sqrt(3))] = 0.3 * 0.05**2
    ctx = Ctx(cell, q)
    z = ctx.to_grid(c).real
    G0 = cell.G[cell.pos[(1, 1)]]
    k = G0 + np.asarray(q)
    p = np.exp(1j * (cell.grid_points() @ G0) + np.linalg.norm(k) * z)
    zx, zy = ctx.grad(Dual(z))
    exact = (np.linalg.norm(k) - 1j * (k[0] * zx.v + k[1] * zy.v)) * p
    errs = []
    for order in (4, 8):
        out = dn_apply(ctx, Dual(z), Dual(np.zeros_like(z), p[None]), order)
        errs.append(np.abs(out.t[0] - exact).max() / np.abs(exact).max())
    assert errs[1] < 1e-7 and errs[1] < 1e-2 * errs[0]


@pytest.mark.parametrize("amp", [0.1, 0.2])
def test_mapped_dn_exact_harmonic_large_amplitude(amp):
    # beyond the series' range (k_c zeta_max = 0.6, 1.3): exact Neumann data of
    # exp(i k.x + |k| z) on the low modes, at a Bloch q
    from rosensweig_ld.mapped import MappedDN
    cell = HexCell(nmax=6)
    c = hex_coeffs(cell, amp)
    c[np.isclose(cell.Gnorm, np.sqrt(3))] = 0.3 * amp**2
    q = np.array([0.13, 0.21])
    ctx = Ctx(cell, q)
    z = ctx.to_grid(c).real
    G0 = cell.G[cell.pos[(1, 1)]]
    k = G0 + q
    p = np.exp(1j * (cell.grid_points() @ G0) + np.linalg.norm(k) * z)
    zx, zy = ctx.grad(Dual(z))
    exact = ctx.to_basis((np.linalg.norm(k) - 1j * (k[0] * zx.v + k[1] * zy.v)) * p)
    err = MappedDN(ns=24).matrix(ctx, z) @ ctx.to_basis(p) - exact
    low = cell.Gnorm <= 2.01
    assert np.abs(err[low]).max() < 1e-8 * np.abs(exact).max()


def test_mapped_shape_derivative_matches_series():
    # dG[h] psi from the shape-derivative formula vs the exact derivative of the series
    from rosensweig_ld.mapped import MappedDN
    cell = HexCell(nmax=5)
    q = np.array([0.17, 0.08])
    ctx = Ctx(cell, q)
    z = ctx.to_grid(hex_coeffs(cell, 0.02)).real
    rng = np.random.default_rng(0)
    low = cell.Gnorm <= 2.01
    hb = np.zeros(cell.K, complex)
    hb[low] = rng.normal(size=low.sum()) + 1j * rng.normal(size=low.sum())
    pb = np.zeros(cell.K, complex)
    pb[low] = rng.normal(size=low.sum())
    pb = 0.5 * (pb + pb[cell.neg].conj())
    h, psi = ctx.to_grid(hb)[None], ctx.to_grid(pb)
    ser = dn_apply(ctx, Dual(z, h), Dual(psi), 10)
    mp = MappedDN(ns=24).apply(ctx, Dual(z, h), Dual(psi))
    d = ctx.to_basis(ser.t[0] - mp.t[0])[low]
    assert np.abs(d).max() < 1e-8 * np.abs(ctx.to_basis(ser.t[0])[low]).max()


@pytest.mark.parametrize("mu", [1.5, 3.0, 20.0])
def test_traction_matches_collocation(mu, dn):
    # 1D profile along G_1 inside the hex cell vs the exact transmission problem
    cell = HexCell(nmax=6)
    a, b, ph = 0.03, 0.021, 0.3
    c = np.zeros(cell.K, complex)
    c[cell.pos[(1, 0)]] = c[cell.pos[(-1, 0)]] = a / 2
    c[cell.pos[(2, 0)]] = b / 2 * np.exp(1j * ph)
    c[cell.pos[(-2, 0)]] = b / 2 * np.exp(-1j * ph)
    f = DNModel(0.0, mu, dn=dn).traction_grid(cell, c, Hi=1.0)
    M = cell.M
    _, fc = traction_collocation(lambda x: a * np.cos(x) + b * np.cos(2 * x + ph),
                                 lambda x: -a * np.sin(x) - 2 * b * np.sin(2 * x + ph),
                                 mu, N=24, M=8 * M)
    fc = fc[::8]
    # the mapped solver's Fourier-Galerkin products are truncated at nmax: error
    # 3e-7 at nmax = 6, 6e-9 at nmax = 8 (spectral in nmax, independent of ns)
    tol = 1e-7 if dn == "series" else 1e-6
    assert np.abs(f[:, 0] - fc).max() < tol * np.abs(fc - fc.mean()).max()


def test_flat_dispersion(cell5, dn):
    m = DNModel(0.05, 2.0, dn=dn)
    flat = StaticState(cell5, m, np.zeros(cell5.K, complex))
    q = np.array([0.17, 0.08])
    k = np.linalg.norm(cell5.G + q, axis=1)
    assert np.allclose(bloch_eigs(flat, q), np.sort(k * m.L(k)), atol=1e-10)


def test_hessian_and_mobility_hermitian(cell5, dn):
    m = DNModel(0.0, 2.0, dn=dn)
    c = hex_coeffs(cell5, 0.02)
    q = (0.17, 0.08)
    H = m.hessian(cell5, c, q)
    Gm = m.mobility(cell5, c, q)
    low = cell5.Gnorm <= 2.01  # away from the truncation edge
    A = H[np.ix_(low, low)]
    assert np.abs(A - A.conj().T).max() < 1e-9 * np.abs(A).max()
    if dn == "series":
        assert np.abs(Gm - Gm.conj().T).max() < 1e-12 * np.abs(Gm).max()
    else:  # Galerkin truncation is not symmetric at the edge only
        B = Gm[np.ix_(low, low)]
        assert np.abs(B - B.conj().T).max() < 1e-12 * np.abs(B).max()


@pytest.mark.parametrize("mu,eps", [(2.0, 0.0), (10.0, 0.1)])
def test_bragg_gap_matches_OR_theory(cell5, mu, eps, dn):
    # (II-1) from the full linearisation around imposed ridges zeta0 = 2R cos(G_1.x)
    m = DNModel(eps, mu, dn=dn)
    R = 1e-3
    c = np.zeros(cell5.K, complex)
    c[cell5.pos[(1, 0)]] = c[cell5.pos[(-1, 0)]] = R
    w2 = bloch_eigs(StaticState(cell5, m, c), [0.5, 0.0])
    w0 = 0.5 * L(0.5, eps)
    pair = sorted(w2, key=lambda v: abs(v - w0))[:2]
    assert abs(pair[0] - pair[1]) / gap_1d_prediction(R, eps, beta(mu)) == pytest.approx(1, abs=2e-4)


@pytest.mark.parametrize("Theta", [0.0, np.pi / 2])
def test_dirac_levels_match_OR_theory(cell5, Theta, dn):
    # (II-2), (II-3): Dirac doublet at Theta = 0, splittings -> sqrt3 t at Theta = pi/2
    m = DNModel(0.0, 2.0, dn=dn)
    R = 5e-4
    st = StaticState(cell5, m, hex_coeffs(cell5, R, (Theta, 0.0, 0.0)))
    K = np.array([np.cos(np.pi / 6), np.sin(np.pi / 6)]) / np.sqrt(3)
    kap = 1 / np.sqrt(3)
    w2 = bloch_eigs(st, K)
    trip = np.sort(sorted(w2, key=lambda v: abs(v - kap * L(kap, 0.0)))[:3])
    t = t_K_prediction(R, 0.0, beta(2.0))
    pred = np.diff(dirac_levels_prediction(R, 0.0, beta(2.0), Theta))
    assert np.max(np.abs(np.diff(trip) - pred)) < 0.05 * t
    if Theta == 0.0:
        assert abs(trip[2] - trip[1]) < 1e-9 * t


def test_static_hexagon_near_onset(dn):
    # lower (unstable) branch near eps = 0: R ~ -2 eps / gamma, Goldstone pair,
    # A1 unstable, and the triad-phase mode on (I-6): omega_B^2 = 9 beta (1 + eps) R
    cell = HexCell(nmax=4)
    m = DNModel(-0.002, 2.0, dn=dn)
    st = HexSolver(cell, m).solve(R0=m.hex_lower_branch_guess())
    assert st.converged
    assert st.R == pytest.approx(m.hex_lower_branch_guess(), rel=0.01)
    d = {list(irr)[0]: w2 for w2, irr in gamma_pattern_modes(st)}
    assert set(d) == {"E1", "A1", "E2", "B1"}
    assert np.max(np.abs(d["E1"])) < 1e-8 * d["B1"][0]
    assert d["A1"][0] < 0 < d["E2"][0]
    assert d["B1"][0] / m.omega2_B_prediction(st.R) == pytest.approx(1, abs=0.01)


def _rand_low(cell, rng, kmax):
    low = cell.Gnorm <= kmax
    v = np.zeros(cell.K, complex)
    v[low] = rng.normal(size=low.sum()) + 1j * rng.normal(size=low.sum())
    return 0.5 * (v + v[cell.neg].conj())


def test_mapped_tangent_is_exact_discrete_derivative():
    # zeta tangent of MappedDN.apply == finite difference of the discrete operator
    # (truncation depth H held fixed), at an amplitude where the continuum shape
    # derivative differs from it by ~10 % on the edge modes
    from rosensweig_ld.mapped import MappedDN
    cell = HexCell(nmax=5)
    ctx = Ctx(cell)
    c = hex_coeffs(cell, 0.15)
    c[np.isclose(cell.Gnorm, np.sqrt(3))] = 0.03
    z = ctx.to_grid(c).real
    rng = np.random.default_rng(1)
    hb, pb = _rand_low(cell, rng, 3.1), _rand_low(cell, rng, 3.1)
    h, psi = ctx.to_grid(hb).real, ctx.to_grid(pb)
    be = MappedDN(ns=20)
    t = ctx.to_basis(be.apply(ctx, Dual(z, h[None]), Dual(psi)).t[0])
    H = be.depth + np.abs(z).max()

    def Gz(zz):
        return MappedDN(ns=20, depth=H - np.abs(zz).max()).matrix(ctx, zz) @ pb

    d = 1e-5
    fd = (Gz(z + d * h) - Gz(z - d * h)) / (2 * d)
    assert np.abs(t - fd).max() < 1e-7 * np.abs(fd).max()


def test_mapped_translation_equivariance():
    # U''[c] (d.grad c) = d.grad U'[c] for any c (not only at equilibrium): the discrete
    # model is translation invariant once the grid resolves the map coefficients
    cell = HexCell(nmax=4, oversample=2.5)
    c = hex_coeffs(cell, 0.12)
    c[np.isclose(cell.Gnorm, np.sqrt(3))] = 0.03
    m = DNModel(0.05, 2.0, dn="mapped")
    dvec = np.array([0.3, 0.1])
    T = 1j * (cell.G @ dvec)
    Hv = m.hessian_apply(cell, c, (0.0, 0.0), (T * c)[:, None])[:, 0]
    g = m.gradient(cell, c)
    g[cell.i0] = 0.0
    Hv[cell.i0] = 0.0
    # 1e-13 with oversample 2.5; 1e-7 on the default (cubic-alias-free) grid
    assert np.abs(Hv - T * g).max() < 1e-10 * np.abs(g).max()
