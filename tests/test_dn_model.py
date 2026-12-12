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


@pytest.mark.parametrize("mu", [1.5, 3.0, 20.0])
def test_traction_matches_collocation(mu):
    # 1D profile along G_1 inside the hex cell vs the exact transmission problem
    cell = HexCell(nmax=6)
    a, b, ph = 0.03, 0.021, 0.3
    c = np.zeros(cell.K, complex)
    c[cell.pos[(1, 0)]] = c[cell.pos[(-1, 0)]] = a / 2
    c[cell.pos[(2, 0)]] = b / 2 * np.exp(1j * ph)
    c[cell.pos[(-2, 0)]] = b / 2 * np.exp(-1j * ph)
    f = DNModel(0.0, mu).traction_grid(cell, c, Hi=1.0)
    M = cell.M
    _, fc = traction_collocation(lambda x: a * np.cos(x) + b * np.cos(2 * x + ph),
                                 lambda x: -a * np.sin(x) - 2 * b * np.sin(2 * x + ph),
                                 mu, N=24, M=8 * M)
    fc = fc[::8]
    assert np.abs(f[:, 0] - fc).max() < 1e-7 * np.abs(fc - fc.mean()).max()


def test_flat_dispersion(cell5):
    m = DNModel(0.05, 2.0)
    flat = StaticState(cell5, m, np.zeros(cell5.K, complex))
    q = np.array([0.17, 0.08])
    k = np.linalg.norm(cell5.G + q, axis=1)
    assert np.allclose(bloch_eigs(flat, q), np.sort(k * m.L(k)), atol=1e-10)


def test_hessian_and_mobility_hermitian(cell5):
    m = DNModel(0.0, 2.0)
    c = hex_coeffs(cell5, 0.02)
    q = (0.17, 0.08)
    H = m.hessian(cell5, c, q)
    Gm = m.mobility(cell5, c, q)
    low = cell5.Gnorm <= 2.01  # away from the truncation edge
    A = H[np.ix_(low, low)]
    assert np.abs(A - A.conj().T).max() < 1e-9 * np.abs(A).max()
    assert np.abs(Gm - Gm.conj().T).max() < 1e-12 * np.abs(Gm).max()


@pytest.mark.parametrize("mu,eps", [(2.0, 0.0), (10.0, 0.1)])
def test_bragg_gap_matches_OR_theory(cell5, mu, eps):
    # (II-1) from the full linearisation around imposed ridges zeta0 = 2R cos(G_1.x)
    m = DNModel(eps, mu)
    R = 1e-3
    c = np.zeros(cell5.K, complex)
    c[cell5.pos[(1, 0)]] = c[cell5.pos[(-1, 0)]] = R
    w2 = bloch_eigs(StaticState(cell5, m, c), [0.5, 0.0])
    w0 = 0.5 * L(0.5, eps)
    pair = sorted(w2, key=lambda v: abs(v - w0))[:2]
    assert abs(pair[0] - pair[1]) / gap_1d_prediction(R, eps, beta(mu)) == pytest.approx(1, abs=2e-4)


@pytest.mark.parametrize("Theta", [0.0, np.pi / 2])
def test_dirac_levels_match_OR_theory(cell5, Theta):
    # (II-2), (II-3): Dirac doublet at Theta = 0, splittings -> sqrt3 t at Theta = pi/2
    m = DNModel(0.0, 2.0)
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


def test_static_hexagon_near_onset():
    # lower (unstable) branch near eps = 0: R ~ -2 eps / gamma, Goldstone pair,
    # A1 unstable, and the triad-phase mode on (I-6): omega_B^2 = 9 beta (1 + eps) R
    cell = HexCell(nmax=4)
    m = DNModel(-0.002, 2.0)
    st = HexSolver(cell, m).solve(R0=m.hex_lower_branch_guess())
    assert st.converged
    assert st.R == pytest.approx(m.hex_lower_branch_guess(), rel=0.01)
    d = {list(irr)[0]: w2 for w2, irr in gamma_pattern_modes(st)}
    assert set(d) == {"E1", "A1", "E2", "B1"}
    assert np.max(np.abs(d["E1"])) < 1e-8 * d["B1"][0]
    assert d["A1"][0] < 0 < d["E2"][0]
    assert d["B1"][0] / m.omega2_B_prediction(st.R) == pytest.approx(1, abs=0.01)
