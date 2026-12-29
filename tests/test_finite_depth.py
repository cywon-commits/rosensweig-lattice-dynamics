"""Finite depth (I-4): the layer DN operators of dn.py and the flat-surface limits.

Checks: the layer DN series against the exact Neumann data of a layer harmonic, the flat
dispersion omega^2 = G0(k) L(k) with G0 = k tanh(kh) and the finite-depth magnetic symbol,
the deep limit, and the static hexagon near onset at finite depth (Goldstone pair)."""

import numpy as np
import pytest

from rosensweig_ld.lattice import HexCell
from rosensweig_ld.dn import DNModel, Ctx, Dual, dn_apply, layer_factor
from rosensweig_ld.static import HexSolver, StaticState
from rosensweig_ld.bloch import bloch_eigs, gamma_pattern_modes, acoustic_speeds, phonon_prediction


def hex_coeffs(cell, R):
    c = np.zeros(cell.K, complex)
    for mn in ((1, 0), (0, 1), (-1, -1)):
        c[cell.pos[mn]] = R
        c[cell.pos[(-mn[0], -mn[1])]] = R
    return c


@pytest.mark.parametrize("h,r", [(0.7, 0.0), (0.5, 0.5), (1.2, 3.0)])
@pytest.mark.parametrize("q", [(0.0, 0.0), (0.13, 0.21)])
def test_layer_dn_exact_harmonic(h, r, q):
    # phi = [cosh k(z+h) + r sinh k(z+h)] exp(i k.x): satisfies the layer matching condition
    cell = HexCell(nmax=6)
    c = hex_coeffs(cell, 0.02)
    c[np.isclose(cell.Gnorm, np.sqrt(3))] = 0.3 * 0.02**2
    ctx = Ctx(cell, q)
    z = ctx.to_grid(c).real
    G0 = cell.G[cell.pos[(1, 1)]]
    k = G0 + np.asarray(q)
    kn = np.linalg.norm(k)
    e = np.exp(1j * (cell.grid_points() @ G0))
    cz = np.cosh(kn * (z + h)) + r * np.sinh(kn * (z + h))
    dcz = kn * (np.sinh(kn * (z + h)) + r * np.cosh(kn * (z + h)))
    p = cz * e
    zx, zy = ctx.grad(Dual(z))
    exact = (dcz - 1j * (k[0] * zx.v + k[1] * zy.v) * cz) * e
    out = dn_apply(ctx, Dual(z), Dual(np.zeros_like(z), p[None]), 10, layer=(h, r))
    # the series converges more slowly than in the deep layer (zeta_max / h enters)
    assert np.abs(out.t[0] - exact).max() < 1e-8 * np.abs(exact).max()


@pytest.mark.parametrize("h,r", [(0.7, 0.0), (1.0, 0.4)])
def test_mapped_layer_exact_harmonic_large_amplitude(h, r):
    from rosensweig_ld.mapped import MappedDN
    cell = HexCell(nmax=6, oversample=2.0)
    c = hex_coeffs(cell, 0.06)                       # zeta_max ~ 0.36 = h / 2
    ctx = Ctx(cell, (0.11, 0.05))
    z = ctx.to_grid(c).real
    G0 = cell.G[cell.pos[(1, 1)]]
    k = G0 + ctx.q
    kn = np.linalg.norm(k)
    e = np.exp(1j * (cell.grid_points() @ G0))
    cz = np.cosh(kn * (z + h)) + r * np.sinh(kn * (z + h))
    dcz = kn * (np.sinh(kn * (z + h)) + r * np.cosh(kn * (z + h)))
    zx, zy = ctx.grad(Dual(z))
    exact = (dcz - 1j * (k[0] * zx.v + k[1] * zy.v) * cz) * e
    out = MappedDN(ns=24, depth=h, bottom=r).apply(ctx, Dual(z), Dual(np.zeros_like(z), (cz * e)[None]))
    assert np.abs(out.t[0] - exact).max() < 1e-7 * np.abs(exact).max()


def test_layer_factor_limits():
    k = np.linspace(0.5, 3, 7)
    assert np.allclose(layer_factor(k, None), 1.0)
    assert np.allclose(layer_factor(k, 1.0, 0.0), np.tanh(k))
    assert np.allclose(layer_factor(k, 1.0, 1.0), 1.0)        # same medium below: deep
    assert np.allclose(layer_factor(k, 40.0, 0.3), 1.0)


@pytest.mark.parametrize("dn", ["series", "mapped"])
@pytest.mark.parametrize("depth,mu_b", [(1.0, 1.0), (0.6, 1.0), (0.8, 1e3)])
def test_flat_dispersion_finite_depth(depth, mu_b, dn):
    cell = HexCell(nmax=5)
    m = DNModel(0.05, 2.0, depth=depth, mu_b=mu_b, dn=dn)
    flat = StaticState(cell, m, np.zeros(cell.K, complex))
    q = np.array([0.17, 0.08])
    k = np.linalg.norm(cell.G + q, axis=1)
    assert np.allclose(bloch_eigs(flat, q), np.sort(m.G0(k) * m.L(k)), atol=1e-10)
    # onset: L(kc) = 0 at eps = 0 with L'(kc) = 0
    m0 = DNModel(0.0, 2.0, depth=depth, mu_b=mu_b)
    dk = 1e-4
    assert abs(m0.L(m0.kc)) < 1e-10
    assert abs(m0.L(m0.kc + dk) - m0.L(m0.kc - dk)) / (2 * dk) < 1e-6


def test_deep_limit():
    md, mf = DNModel(0.03, 2.0), DNModel(0.03, 2.0, depth=40.0)
    assert mf.kc == pytest.approx(1.0, abs=1e-6)
    assert mf.H_i == pytest.approx(md.H_i, rel=1e-8)
    k = np.linspace(0.2, 3, 9)
    assert np.allclose(mf.L(k), md.L(k), atol=1e-10)


@pytest.mark.parametrize("dn", ["series", "mapped"])
def test_static_hexagon_finite_depth(dn):
    m = DNModel(-0.002, 1.5, depth=0.8, dn=dn)
    cell = HexCell(nmax=4, kp=m.kc)
    st = HexSolver(cell, m).solve(R0=m.hex_lower_branch_guess())
    assert st.converged and st.R > 1e-3
    d = {list(irr)[0]: w2 for w2, irr in gamma_pattern_modes(st)}
    assert np.max(np.abs(d["E1"])) < 1e-8 * d["B1"][0]
    assert d["A1"][0] < 0 < d["E2"][0]
