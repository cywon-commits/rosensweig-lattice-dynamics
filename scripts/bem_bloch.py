"""Finite-q Bloch spectrum of a static hexagon on the BEM mesh (large amplitudes).

    python scripts/bem_bloch.py BRANCH.npz EPS [--q qx,qy;qx,qy;...] [--nev 12] [--mesh n,p]
        -> data/bem_bloch_muMU_nN_pP_epsEPS.npz

The state is the branch point nearest to EPS, re-solved on the same mesh or, with --mesh,
transferred (P2 interpolation) to the mesh (n, p) and solved there; the lattice is
pinned at kp = 1 (as the branch). At each q (physical units; default: Gamma-M at 0.1, 0.25,
M, Gamma-K at 0.25, K) the lowest `nev` omega^2 of G_q U''(q) are written, with the two
acoustic branches identified by the overlap with the translation modes q_hat.grad zeta0 and
q_perp.grad zeta0. The BEM discretisation is not translation invariant, so the Goldstone
modes are off zero by the discretisation error; the rank-2 correction of BEMBloch.goldstone
(computed once per state from the q = 0 linearisation on the full mesh) removes it, and both
spectra are written. Check: the small-q speeds against long_wave_speeds (Hellmann-Feynman).
"""

import subprocess
import sys
import time
from pathlib import Path

import numpy as np

from rosensweig_ld.bem.mesh import HexMesh, interpolate
from rosensweig_ld.bem.static import BEMHex
from rosensweig_ld.bem.bloch import BEMBloch

SQ3 = np.sqrt(3.0)
QDEF = [(0.1, 0.0), (0.25, 0.0), (0.5, 0.0), (0.25 * SQ3 / 2, 0.25 / 2), (0.5, 0.5 / SQ3)]


def commit():
    try:
        return subprocess.check_output(["git", "rev-parse", "HEAD"], text=True,
                                       cwd=Path(__file__).resolve().parent).strip()
    except Exception:
        return "unknown"


def main(path, eps_t, qs, nev, mesh=None):
    d = np.load(path)
    mu, n, p = float(d["mu"]), int(d["n"]), float(d["p"])
    first = int(d["folds"][-1]) if "folds" in d.files and len(d["folds"]) else 0
    i = first + int(np.argmin(np.abs(d["eps"][first:] - eps_t)))
    eps = float(d["eps"][i])
    ten = str(d["tension"]) if "tension" in d.files else "fe"
    m = BEMHex(HexMesh(n, p), mu=mu, eps=eps, tension=ten)
    y0 = d["y"][i]
    u0 = y0[:-1]
    if mesh is not None and (mesh[0], mesh[1]) != (n, p):
        ma = m
        n, p = int(mesh[0]), float(mesh[1])
        m = BEMHex(HexMesh(n, p), mu=mu, eps=eps, tension=ten)
        u0 = interpolate(ma.mesh, ma.E @ u0, m.mesh.xy)[m.rep]
    y, ok, _ = m.solve(u0, 1.0, lam0=y0[-1])
    assert ok
    R = m.R(y[:-1], 1.0)
    print(f"mu {mu} n {n} p {p} eps {eps:.5f} R {R:.5f} N {m.mesh.N}", flush=True)
    z = m.E @ y[:-1]
    gx, gy = m.Dx @ z, m.Dy @ z
    t = time.time()
    gold = BEMBloch(m, y, 1.0, np.array([0.1, 0.0])).goldstone()
    T = np.c_[gx, gy]
    print(f"  Goldstone residual |U''_0 t| / |t|: {np.round(np.linalg.norm(gold[0], axis=0) / np.linalg.norm(T, axis=0), 6)} "
          f"({time.time() - t:.0f}s)", flush=True)
    rows, W2, W2raw = [], [], []
    for q in qs:
        q = np.asarray(q, float)
        t = time.time()
        B = BEMBloch(m, y, 1.0, q, gold=gold)
        (w2, X), (w2r, Xr) = B.eigs(both=True)
        qn = np.linalg.norm(q)
        qh = q / qn
        tL = qh[0] * gx + qh[1] * gy
        tT = -qh[1] * gx + qh[0] * gy
        Xn = X / np.linalg.norm(X, axis=0)
        ovL = np.abs(tL.conj() @ Xn) / np.linalg.norm(tL)
        ovT = np.abs(tT.conj() @ Xn) / np.linalg.norm(tT)
        iL, iT = int(np.argmax(ovL)), int(np.argmax(ovT))
        Xrn = Xr / np.linalg.norm(Xr, axis=0)
        jL = int(np.argmax(np.abs(tL.conj() @ Xrn)))
        jT = int(np.argmax(np.abs(tT.conj() @ Xrn)))
        W2.append(w2[:nev])
        W2raw.append(w2r[:nev])
        rows.append([q[0], q[1], qn, w2[iT].real, w2[iL].real, ovT[iT], ovL[iL],
                     np.abs(w2[:nev].imag).max(), w2r[jT].real, w2r[jL].real])
        print(f"  q ({q[0]:.4f}, {q[1]:.4f}): w2 {np.round(w2[:nev].real, 5)} | T {w2[iT].real:.5f} "
              f"(ov {ovT[iT]:.3f}, c {np.sqrt(max(w2[iT].real, 0)) / qn:.4f}) L {w2[iL].real:.5f} "
              f"(ov {ovL[iL]:.3f}, c {np.sqrt(max(w2[iL].real, 0)) / qn:.4f}) | uncorrected T {w2r[jT].real:.5f} "
              f"L {w2r[jL].real:.5f} ({time.time() - t:.0f}s)",
              flush=True)
    out = Path(__file__).resolve().parents[1] / "data" / f"bem_bloch_mu{mu:g}_n{n}_p{p:g}_eps{eps:.3f}.npz"
    np.savez(out, q=np.array(qs, float), w2=np.array(W2), w2_uncorrected=np.array(W2raw),
             table=np.array(rows), goldstone_residual=np.linalg.norm(gold[0], axis=0) / np.linalg.norm(T, axis=0),
             cols=np.array(["qx", "qy", "q", "w2_T", "w2_L", "overlap_T", "overlap_L", "max_imag",
                            "w2_T_uncorrected", "w2_L_uncorrected"]),
             mu=mu, eps=eps, R=R, n=n, p=p, kp=1.0, N=m.mesh.N, branch=str(path), commit=commit(),
             note="lowest nev omega^2 of G_q U''(q) (bem.bloch, continuum shape derivative), with the "
                  "rank-2 Goldstone correction (BEMBloch.goldstone) and without; acoustic branches by "
                  "overlap with q_hat.grad zeta0 and q_perp.grad zeta0")
    print("wrote", out)


if __name__ == "__main__":
    a = sys.argv[1:]
    opt = lambda k, dflt: (a[a.index(k) + 1] if k in a else dflt)
    qs = QDEF if "--q" not in a else [tuple(float(v) for v in s.split(",")) for s in opt("--q", "").split(";")]
    ms = opt("--mesh", None)
    main(a[0], float(a[1]), qs, int(opt("--nev", 12)),
         None if ms is None else tuple(float(v) for v in ms.split(",")))
