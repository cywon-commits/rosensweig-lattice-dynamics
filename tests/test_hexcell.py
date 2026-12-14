"""Nonlinear static solver (hexagonal cell): stored result, symmetry reduction, energy variation."""
import numpy as np

from rosensweig_ld.hexcell import HexCell

A0 = 4*np.pi/np.sqrt(3)*np.array([[1.0, 0.5], [0.0, np.sqrt(3)/2]])


def star(cell):
    b1, b2 = cell.Bv[:, 0], cell.Bv[:, 1]
    return cell.star([b1, b2, b1 + b2]) if abs(np.linalg.norm(b1 + b2) - np.linalg.norm(b1)) < 1e-9 \
        else cell.star([b1, b2, b1 - b2])


def test_hexagon_state_chi05():
    """chi = 0.5, k = 1, M = M_c, N = 24: energy, <h^2> and tip height as in data/hex_elastic.json."""
    cell = HexCell(0.5, N=24, Nz=12, A=A0, ops='D6')
    h, it, ok = cell.anderson(0.22*star(cell), tol=1e-10)
    assert ok
    assert abs(cell.energy(h) - (-2.0540771129676e-4)) < 1e-12
    assert abs(cell.mean(h**2) - 0.043302608025) < 1e-9
    assert abs(h.max() - 0.577014698986) < 1e-8


def test_d6_equals_c2v_without_shear():
    """The C2v-reduced cell (used for shear) reproduces the D6 state when the lattice is unstrained."""
    f = []
    for ops in ('D6', 'C2v'):
        cell = HexCell(1.0, N=12, Nz=10, A=A0, ops=ops)
        h, it, ok = cell.anderson(0.45*star(cell), tol=1e-10)
        assert ok
        f.append(cell.energy(h))
    assert abs(f[0] - f[1]) < 1e-12


def test_flat_surface_is_stationary_and_cycle_contracts():
    """Flat surface: T[0] = 0; linear contraction of the cycle on the critical mode is (M/M_c)^2."""
    cell = HexCell(1.0, N=12, Nz=10, A=A0, ops='D6')
    assert np.max(np.abs(cell.T(0*cell.xy[:, 0]))) < 1e-12
    r = 0.9
    d = 1e-6*star(cell)
    lam = (cell.T(d, H1=r*cell.Hc) @ d)/(d @ d)
    assert abs(lam - r**2) < 1e-4
