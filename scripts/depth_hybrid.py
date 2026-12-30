"""Finite depth: the longitudinal phonon and the shallow-water (mean-level) wave.

    python scripts/depth_hybrid.py MU H EPS [--nmax 4] [--series]
        -> data/depth_hybrid_muMU_hH_epsEPS.npz

At finite depth the mean level (the G = 0 component of the periodic part) carries an
acoustic wave of speed ~ sqrt(g h). It has the symmetry of the longitudinal phonon, so the two
can repel. On the pinned (kp = k_c) upper-branch state at EPS, for small q along Gamma-M:

- the full Bloch spectrum: the three acoustic branches (T, L, shallow water), with the overlap
  of each eigenvector with the translation modes and its weight on G = 0;
- Rayleigh-Ritz problems K a = omega^2 M a (K = V^H U'' V, M = V^H G_q^-1 V) on
  v_L = d zeta0/dx (the longitudinal translation), v_0 = the G = 0 plane wave and v_A = zeta0
  (amplitude modulation): {v_L, v_0} (diagonal: uncoupled c_L0, c_sw0), {v_L, v_A} and
  {v_L, v_0, v_A}. Ritz values are upper bounds within the acoustic sector.
"""

import subprocess
import sys
from pathlib import Path

import numpy as np

from rosensweig_ld.lattice import HexCell
from rosensweig_ld.dn import DNModel
from rosensweig_ld.static import HexSolver
from rosensweig_ld.bloch import bloch_eigs

QS = (0.005, 0.01, 0.02)


def commit():
    try:
        return subprocess.check_output(["git", "rev-parse", "--short", "HEAD"],
                                       cwd=Path(__file__).resolve().parent, text=True).strip()
    except Exception:
        return "unknown"


def upper_state(mu, h, eps, nmax, mapped):
    kw = dict(dn="mapped", ns=24) if mapped else {}
    over = 2.5 if mapped else 1.0
    M = lambda e: DNModel(e, mu, depth=h, **kw)
    b = (mu - 1) / (mu + 1)
    m = M(-0.006 * b)
    kc = m.kc
    cell = HexCell(nmax=4, kp=kc, oversample=over)
    sol = HexSolver(cell, m)
    st = sol.solve(R0=m.hex_lower_branch_guess())
    br, folds = sol.continuation(st, ds=0.012 * b, steps=600, direction=-1,
                                 eps_range=(-1, max(eps, m.eps) + 0.01),
                                 stop=lambda s: s.R > 0.4 or -s.grid().min() > 0.8 * h)
    up = br[folds[0]:]
    s0 = up[int(np.argmin([abs(s.eps - eps) for s in up]))]
    mt = M(s0.eps)
    solb = HexSolver(cell, mt)
    ab = (solb.B.T @ s0.c.real) / np.sum(solb.B, axis=0)
    sf = HexSolver(HexCell(nmax=nmax, kp=kc, oversample=over), mt)
    a0 = np.zeros(len(sf.orbits))
    a0[:len(ab)] = ab
    st = sf.solve(a0=a0, tol=1e-10)
    assert st.converged
    return st


def main(mu, h, eps, nmax, mapped):
    st = upper_state(mu, h, eps, nmax, mapped)
    cell, model = st.cell, st.model
    print(f"mu {mu} h {h} eps {model.eps:.5f} kc {cell.kp:.5f} R {st.R:.4f} sqrt(g h) {np.sqrt(h):.4f}",
          flush=True)
    vL = 1j * cell.G[:, 0] * st.c
    vT = 1j * cell.G[:, 1] * st.c
    rows = []
    for qm in QS:
        q = np.array([qm, 0.0])
        w2, V, _, keep = bloch_eigs(st, q, vectors=True)
        Vn = V / np.linalg.norm(V, axis=0)
        ovL = np.abs(vL.conj() @ Vn) / np.linalg.norm(vL)
        ovT = np.abs(vT.conj() @ Vn) / np.linalg.norm(vT)
        w0 = np.abs(Vn[cell.i0])
        iT = int(np.argmax(ovT))
        iL = int(np.argmax(ovL))
        # shallow-water branch: the acoustic eigenvalue (omega/q < 5) with the largest G = 0 weight
        ac = [i for i in range(len(w2)) if 0 < w2[i] < (5 * qm) ** 2 and i not in (iT, iL)]
        isw = max(ac, key=lambda i: w0[i]) if ac else -1
        # Rayleigh-Ritz on {v_L, e_0} and on {v_L, e_0, v_A} (v_A = zeta0: amplitude mode)
        e0 = np.zeros(cell.K, complex)
        e0[cell.i0] = 1.0
        vA = st.c.astype(complex).copy()
        vA[cell.i0] = 0.0
        H = model.hessian(cell, st.c, q)[np.ix_(keep, keep)]
        Gm = model.mobility(cell, st.c, q)[np.ix_(keep, keep)]

        def ritz(*vs):
            Vb = np.column_stack(vs)[keep]
            K2 = Vb.conj().T @ H @ Vb
            M2 = Vb.conj().T @ np.linalg.solve(Gm, Vb)
            K2, M2 = 0.5 * (K2 + K2.conj().T), 0.5 * (M2 + M2.conj().T)
            lam = np.sort(np.linalg.eigvals(np.linalg.solve(M2, K2)).real)
            return K2, M2, np.sqrt(np.clip(lam, 0, None)) / qm

        K2, M2, c2 = ritz(vL, e0)
        cL0 = np.sqrt(K2[0, 0].real / M2[0, 0].real) / qm
        csw0 = np.sqrt(K2[1, 1].real / M2[1, 1].real) / qm
        c3 = ritz(vL, e0, vA)[2]
        cLA = ritz(vL, vA)[2]
        cs = [np.sqrt(w2[i]) / qm if i >= 0 else np.nan for i in (iT, iL, isw)]
        rows.append([qm, *cs, cL0, csw0, *c2, w0[iL], w0[isw] if isw >= 0 else np.nan,
                     cLA[0], c3[0], c3[1]])
        print(f"  q {qm}: full c_T {cs[0]:.4f} c_L {cs[1]:.4f} c_sw {cs[2]:.4f} (G=0 weight L {w0[iL]:.3f}, "
              f"sw {w0[isw] if isw >= 0 else np.nan:.3f}) | 2x2: uncoupled c_L0 {cL0:.4f} c_sw0 {csw0:.4f} "
              f"-> {c2[0]:.4f}, {c2[1]:.4f} | {{L, A}} {cLA[0]:.4f} | {{L, 0, A}} {c3[0]:.4f}, {c3[1]:.4f} | "
              f"sqrt3 c_T {np.sqrt(3) * cs[0]:.4f}", flush=True)
    out = (Path(__file__).resolve().parents[1] / "data"
           / f"depth_hybrid_mu{mu:g}_h{h:g}_eps{model.eps:.3f}.npz")
    np.savez(out, table=np.array(rows),
             columns=np.array(["q", "cT", "cL", "csw", "cL0_2x2", "csw0_2x2", "c_lo_2x2", "c_hi_2x2",
                               "G0_weight_L", "G0_weight_sw", "cL_ritz_LA", "c_lo_ritz_L0A",
                               "c_hi_ritz_L0A"]),
             mu=mu, h=h, eps=model.eps, R=st.R, kc=cell.kp, nmax=nmax,
             dn="mapped" if mapped else "series", commit=commit(),
             note="pinned upper-branch state; full Bloch acoustic speeds along Gamma-M and the 2x2 "
                  "Rayleigh-Ritz problem on {d zeta0/dx, G = 0 plane wave}")
    print("wrote", out)


if __name__ == "__main__":
    a = sys.argv[1:]
    opt = lambda k, d: (a[a.index(k) + 1] if k in a else d)
    main(float(a[0]), float(a[1]), float(a[2]), int(opt("--nmax", 4)), "--series" not in a)
