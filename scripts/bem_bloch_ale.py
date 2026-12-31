"""Bloch spectrum of a static BEM hexagon with node-motion (ALE) acoustic dofs (bem.ale).

    python scripts/bem_bloch_ale.py BRANCH.npz EPS [--r r1,r2] [--tip RC] [--q qx,qy;...] [--nev 8]
        -> data/bem_bloch_ale_muMU_nN_pP_epsEPS_rR1_R2.npz

The acoustic part of each Bloch mode is carried by a rigid node shift near the tip (cutoff
r1, r2, first order in q) and by heights elsewhere; the node-motion responses are exact
derivatives of the full-mesh discrete residual (2 x 6 full-mesh assemblies, cached in
data/bem_ale_resp_*.npz). --tip RC uses node-coordinate dofs within RC of the tip (vertex
nodes along the static normal, midside nodes vertical) with exact columns (one full-mesh FD
per C6v orbit, cached in data/bem_ale_tip_*.npz); RC must exceed r2. Needed at mu_r = 10
(negative tip modes and cutoff-dependent speeds without it). Direct form omega^2 h = G_q U''_ALE(q) h; acoustic branches by overlap with
q_hat.grad zeta0 and q_perp.grad zeta0.
"""

import subprocess
import sys
import time
from pathlib import Path

import numpy as np

from rosensweig_ld.bem.ale import ale_local, ale_K, ale_operator, ale_responses, bloch_phase, continuum_q0, tip_node_correction
from rosensweig_ld.bem.bloch import BEMBloch
from rosensweig_ld.bem.mesh import HexMesh
from rosensweig_ld.bem.static import BEMHex

SQ3 = np.sqrt(3.0)
DATA = Path(__file__).resolve().parents[1] / "data"


def commit():
    try:
        return subprocess.check_output(["git", "rev-parse", "--short", "HEAD"], text=True,
                                       cwd=Path(__file__).resolve().parent).strip()
    except Exception:
        return "unknown"


def main(path, eps_t, r1, r2, rtip, qs, nev):
    d = np.load(path)
    mu, n, p = float(d["mu"]), int(d["n"]), float(d["p"])
    first = int(d["folds"][-1]) if "folds" in d.files and len(d["folds"]) else 0
    i = first + int(np.argmin(np.abs(d["eps"][first:] - eps_t)))
    m = BEMHex(HexMesh(n, p), mu=mu, eps=float(d["eps"][i]))
    y, ok, _ = m.solve(d["y"][i][:-1], 1.0, lam0=d["y"][i][-1])
    assert ok
    tag = f"mu{mu:g}_n{n}_p{p:g}_eps{m.eps:.3f}"
    print(f"mu {mu} n {n} p {p} eps {m.eps:.5f} N {m.mesh.N}", flush=True)
    mesh = m.mesh
    z = m.E @ y[:-1]
    T = np.c_[m.Dx @ z, m.Dy @ z]
    W = m.wm
    f = DATA / f"bem_ale_resp_{tag}_r{r1:g}_{r2:g}.npz"
    if f.exists():
        resp = dict(np.load(f))
    else:
        t0 = time.time()
        resp = ale_responses(m, y, r1, r2, order=1, verbose=True)
        np.savez(f, **resp)
        print(f"  node-motion responses ({time.time() - t0:.0f}s)", flush=True)
    B0 = continuum_q0(BEMBloch(m, y, 1.0, np.array([0.1, 0.0])))
    D = None
    if rtip > 0:
        f = DATA / f"bem_ale_tip_{tag}_rc{rtip:g}.npz"
        if f.exists():
            g = np.load(f)
            D, EE = g["D"], g["EE"]
        else:
            t0 = time.time()
            D, EE = tip_node_correction(m, y, rtip, B0, verbose=True)
            np.savez_compressed(f, D=D, EE=EE)
            print(f"  tip columns ({time.time() - t0:.0f}s)", flush=True)
        Binv = np.linalg.inv(EE)
        D = D @ Binv                 # height-space correction at q = 0
    Dfix = D if D is not None else 0.0

    def H0(V):
        return B0._hessian(np.asarray(V, complex)).real + Dfix @ V

    loc = ale_local(resp, H0, T, mesh.xy)
    K0 = loc["K0"]
    nT = np.linalg.norm(T, axis=0)
    print(f"  node-motion Goldstone residual |K(0)|/|t| {np.round(np.linalg.norm(K0, axis=0) / nT, 4)} "
          f"(height form: {np.round(np.linalg.norm(H0(T), axis=0) / nT, 2)})", flush=True)
    del B0
    rows, W2 = [], []
    for q in qs:
        q = np.asarray(q, float)
        t0 = time.time()
        B = BEMBloch(m, y, 1.0, q)
        H = B._hessian()
        if D is not None:
            H = H + bloch_phase(D @ EE, mesh.xy, q) @ Binv
        K = ale_K(B, H, T, loc)
        U = ale_operator(H, K, T, W, mesh.xy, q)
        w2, X = np.linalg.eig(B.mobility() @ U)
        o = np.argsort(w2.real)
        w2, X = w2[o], X[:, o]
        qn = np.linalg.norm(q)
        qh = q / qn
        Tq = np.exp(-1j * (mesh.xy @ q))[:, None] * T
        tL, tT = Tq @ qh, Tq @ np.array([-qh[1], qh[0]])
        Xn = X / np.linalg.norm(X, axis=0)
        ovL = np.abs(tL.conj() @ Xn) / np.linalg.norm(tL)
        ovT = np.abs(tT.conj() @ Xn) / np.linalg.norm(tT)
        iL, iT = int(np.argmax(ovL)), int(np.argmax(ovT))
        W2.append(w2[:nev])
        rows.append([q[0], q[1], qn, w2[iT].real, w2[iL].real, ovT[iT], ovL[iL], np.abs(w2[:nev].imag).max()])
        cT = np.sqrt(max(w2[iT].real, 0)) / qn
        cL = np.sqrt(max(w2[iL].real, 0)) / qn
        print(f"  q ({q[0]:.4f}, {q[1]:.4f}): w2 {np.round(w2[:nev].real, 5)} | T {w2[iT].real:.6f} c {cT:.4f} "
              f"| L {w2[iL].real:.6f} c {cL:.4f} ({time.time() - t0:.0f}s)", flush=True)
    out = DATA / f"bem_bloch_ale_{tag}_r{r1:g}_{r2:g}_tip{rtip:g}.npz"
    np.savez(out, q=np.array(qs, float), w2=np.array(W2), table=np.array(rows),
             cols=np.array(["qx", "qy", "q", "w2_T", "w2_L", "overlap_T", "overlap_L", "max_imag"]),
             K0=np.linalg.norm(K0, axis=0) / nT, mu=mu, eps=m.eps, n=n, p=p, r1=r1, r2=r2, rtip=rtip,
             N=mesh.N, branch=str(path), commit=commit(),
             note="omega^2 of G_q U''_ALE(q) (bem.ale): node-motion acoustic dofs (localised form, phased projection), node-coordinate exact tip columns, K(0) subtracted")
    print("wrote", out)


if __name__ == "__main__":
    a = sys.argv[1:]
    opt = lambda k, dflt: (a[a.index(k) + 1] if k in a else dflt)
    r1, r2 = (float(v) for v in opt("--r", "0.1,0.6").split(","))
    qdef = "0.02,0;0.05,0;0.1,0;0.25,0;0.5,0;0.5,0.288675"
    qs = [tuple(float(v) for v in s.split(",")) for s in opt("--q", qdef).split(";")]
    main(a[0], float(a[1]), r1, r2, float(opt("--tip", 0.0)), qs, int(opt("--nev", 8)))
