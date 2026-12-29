"""C3v sector of the static solver (Theta != 0, paper II).

Checks: the C3v basis spans exactly the C3v-symmetric real fields; without a symmetry-
breaking force the C3v Newton returns the C6v hexagon (Theta = 0); a small B-type pressure
on the first star gives Theta = 3 h kp / (R omega_B^2) (linear response through the
triad-phase mode, omega_B^2 from the independent Gamma-point Bloch problem)."""

import numpy as np
import pytest

from rosensweig_ld.lattice import HexCell
from rosensweig_ld.toy import ToyModel
from rosensweig_ld.dn import DNModel
from rosensweig_ld.static import HexSolver, Forced, c3v_basis, theta, C3V_OPS
from rosensweig_ld.bloch import gamma_pattern_modes


def test_c3v_basis_spans_symmetric_fields():
    cell = HexCell(nmax=5)
    B, _ = c3v_basis(cell)
    rng = np.random.default_rng(0)
    c = rng.normal(size=cell.K) + 1j * rng.normal(size=cell.K)
    c = 0.5 * (c + c[cell.neg].conj())
    c = sum(cell.apply(g, c) for g in C3V_OPS) / len(C3V_OPS)     # C3v average
    c[cell.i0] = 0.0
    a, *_ = np.linalg.lstsq(np.vstack([B.real, B.imag]),
                            np.concatenate([c.real, c.imag]), rcond=None)
    assert np.allclose(B @ a, c, atol=1e-12)
    # every column is a real field with the C3v symmetry, and Theta is free (C2 broken)
    for v in B.T:
        assert np.allclose(v[cell.neg], v.conj())
        for g in C3V_OPS:
            assert np.allclose(cell.apply(g, v), v)
    assert any(not np.allclose(v[cell.neg], v) for v in B.T)


def _first_star_B(cell):
    p = np.zeros(cell.K, complex)
    for mn in ((1, 0), (0, 1), (-1, -1)):
        p[cell.pos[mn]] = 1j
        p[cell.pos[(-mn[0], -mn[1])]] = -1j
    return p


@pytest.mark.parametrize("model,nmax", [(ToyModel(0.01, 0.1), 5),
                                        (DNModel(-0.002, 2.0), 4)])
def test_c3v_unforced_and_linear_response(model, nmax):
    cell = HexCell(nmax=nmax)
    s6 = HexSolver(cell, model)
    R0 = model.hex_amplitude_guess() if hasattr(model, "hex_amplitude_guess") else model.hex_lower_branch_guess()
    st6 = s6.solve(R0=R0)
    assert st6.converged
    s3 = HexSolver(cell, model, sector="C3v")
    st3 = s3.solve(a0=s3.project(st6.c) + 0.02 * st6.R * np.eye(s3.B.shape[1])[1])
    assert st3.converged
    assert abs(theta(st3)) < 1e-10
    assert np.allclose(st3.c, st6.c, atol=1e-12)
    # linear response to a B pressure on the first star
    wB2 = {list(irr)[0]: w2 for w2, irr in gamma_pattern_modes(st6)}["B1"][0]
    h = 1e-3 * abs(st6.R) * wB2
    sf = HexSolver(cell, Forced(model, h * _first_star_B(cell)), sector="C3v")
    stf = sf.solve(a0=sf.project(st6.c))
    assert stf.converged
    pred = 3 * h * cell.kp / (st6.R * wB2)
    assert theta(stf) == pytest.approx(pred, rel=0.03)
