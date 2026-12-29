"""Bloch eigenproblem around a static pattern: omega^2 dzeta = rho^-1 G(zeta0) U''[zeta0] dzeta.

Solved in the symmetrised form G^{1/2} U''(q) G^{1/2} w = rho omega^2 w (Hermitian), with
U''(q) and G(q) = G(zeta0) on Bloch functions supplied by the model (base.Model).
At q = 0 the G = 0 row is dropped (mass conservation; G annihilates constants).
The physical displacement is dzeta = G^{1/2} w.

form="direct" solves the non-symmetrised problem rho omega^2 dzeta = G U'' dzeta instead.
For the exact operators the two agree; for a discretisation whose G and U'' are symmetric
only up to truncation error (the mapped DN solver: 1e-4 at the truncation edge) the
symmetrisation moves the Goldstone modes off zero by that error, while the direct form
is the exact linearisation of the discrete dynamics and keeps them at zero (needed for
acoustic omega^2 ~ q^2). The model's `bloch_form` attribute sets the default.
"""

import numpy as np

from .model import RHO


def _herm(A):
    return 0.5 * (A + A.conj().T)


def bloch_operator(state, q):
    cell, model = state.cell, state.model
    q = np.asarray(q, float)
    kq = np.linalg.norm(cell.G + q, axis=1)
    keep = kq > 1e-12
    H = _herm(model.hessian(cell, state.c, q)[np.ix_(keep, keep)])
    Gm = _herm(model.mobility(cell, state.c, q)[np.ix_(keep, keep)])
    g, U = np.linalg.eigh(Gm)
    Gh = (U * np.sqrt(np.clip(g, 0, None))) @ U.conj().T
    S = _herm(Gh @ H @ Gh) / RHO
    return S, Gh, keep


def _form(state, form):
    return form if form is not None else getattr(state.model, "bloch_form", "sym")


def _direct_eigs(state, q):
    cell, model = state.cell, state.model
    q = np.asarray(q, float)
    keep = np.linalg.norm(cell.G + q, axis=1) > 1e-12
    H = model.hessian(cell, state.c, q)[np.ix_(keep, keep)]
    Gm = model.mobility(cell, state.c, q)[np.ix_(keep, keep)]
    w2, X = np.linalg.eig(Gm @ H / RHO)
    o = np.argsort(w2.real)
    w2, X = w2[o], X[:, o]
    V = np.zeros((cell.K, X.shape[1]), complex)
    V[keep] = X / np.linalg.norm(X, axis=0)
    return w2.real, V, keep


def bloch_eigs(state, q, vectors=False, form=None):
    """omega^2 (ascending) at Bloch q; with vectors: (w2, dzeta coefficients V, W, keep),
    W the symmetrised eigenvectors (form "sym") or the normalised V[keep] ("direct")."""
    if _form(state, form) == "direct":
        w2, V, keep = _direct_eigs(state, q)
        return (w2, V, V[keep], keep) if vectors else w2
    S, Gh, keep = bloch_operator(state, q)
    if not vectors:
        return np.linalg.eigvalsh(S)
    w2, W = np.linalg.eigh(S)
    V = np.zeros((state.cell.K, W.shape[1]), complex)
    V[keep] = Gh @ W  # dzeta coefficients
    return w2, V, W, keep


def gamma_pattern_modes(state, nmodes=6, tol=1e-7, form=None):
    """The pattern modes at Gamma: the eigenvectors (symmetrised basis) with the largest
    weight on the first star. Returns a list of (omega^2 values, irrep dict) for the
    degenerate groups, sorted by omega^2."""
    cell = state.cell
    w2, V, W, keep = bloch_eigs(state, np.zeros(2), vectors=True, form=form)
    star = np.isclose(cell.Gnorm, cell.kp)[keep]
    weight = np.sum(np.abs(W[star]) ** 2, axis=0)
    sel = np.sort(np.argsort(weight)[-nmodes:])
    groups = []
    i = 0
    while i < len(sel):
        j = i + 1
        while j < len(sel) and abs(w2[sel[j]] - w2[sel[i]]) < tol * max(1.0, abs(w2[sel[i]])):
            j += 1
        cols = sel[i:j]
        Wf = np.zeros((cell.K, len(cols)), complex)
        Wf[keep] = W[:, cols]
        Wf = np.linalg.qr(Wf)[0]  # orthonormal basis of the (invariant) span
        chi = cell.characters(Wf)
        groups.append((w2[cols], cell.decompose(chi)))
        i = j
    return groups


def acoustic_speeds(state, qmag=1e-2, angle=0.0, form=None):
    """(c_T, c_L) at |q| = qmag along `angle`. The two acoustic branches are the eigenvectors
    with the largest overlap with the translation modes q_hat.grad zeta0, q_perp.grad zeta0
    (so this also works where optical modes lie lower, e.g. past a pattern instability)."""
    cell = state.cell
    qh = np.array([np.cos(angle), np.sin(angle)])
    qp = np.array([-qh[1], qh[0]])
    w2, V, _, _ = bloch_eigs(state, qmag * qh, vectors=True, form=form)
    Vn = V / np.linalg.norm(V, axis=0)
    tL = 1j * (cell.G @ qh) * state.c
    tT = 1j * (cell.G @ qp) * state.c
    iL = int(np.argmax(np.abs(tL.conj() @ Vn)))
    iT = int(np.argmax(np.abs(tT.conj() @ Vn)))
    return np.sqrt(w2[iT] + 0j).real / qmag, np.sqrt(w2[iL] + 0j).real / qmag


def phonon_prediction(model, kp=1.0, dk=1e-3):
    """(I-3): c_T^2 = L''(kp) G0(kp) / (8 rho), c_L = sqrt3 c_T. In the deep layer L'' = 2 sigma;
    at finite depth (I-4) L'' carries the field through the magnetic symbol (taken by a
    central difference of model.L)."""
    L2 = (model.L(kp + dk) - 2.0 * model.L(kp) + model.L(kp - dk)) / dk**2
    cT = np.sqrt(L2 * model.G0(kp) / (8.0 * RHO))
    return cT, np.sqrt(3.0) * cT
