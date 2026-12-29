"""Finite depth (I-4): phonons of nonlinear static hexagons in a layer of depth h.

    python scripts/depth_phonons.py MU H [--targets e1,e2,...] [--nmax N] [--series]
        -> data/depth_phonons_muMU_hH_nNMAX.npz

Layer of depth h on a rigid, non-magnetic bottom (mu_b = 1); eps is measured from the
finite-depth onset, H_i^2 = H_c(h)^2 (1 + eps), and the lattice is built at k_c(h).
1. Continue the hexagon branch from onset through the saddle node onto the upper branch.
2. At target eps: Newton at kp = k_c(h) (pinned) and at the stress-free kp*.
3. c_T, c_L at |q| = QMAG, against (I-3) with the finite-depth L and G0 = k tanh(kh):
   c_T^2 = L''(kp) G0(kp) / 8.
Default backend: mapped Fourier-Chebyshev DN (rosensweig_ld.mapped) with the layer bottoms.
"""

import subprocess
import sys
from pathlib import Path

import numpy as np

from rosensweig_ld.lattice import HexCell
from rosensweig_ld.dn import DNModel
from rosensweig_ld.static import HexSolver, refine_fold, stress_free_kp
from rosensweig_ld.bloch import acoustic_speeds, phonon_prediction

QMAG = 1e-2
NMAX_BRANCH = 4
OVERSAMPLE = 2.5


def commit():
    try:
        return subprocess.check_output(["git", "rev-parse", "HEAD"], text=True,
                                       cwd=Path(__file__).resolve().parent).strip()
    except Exception:
        return "unknown"


def main(mu, h, targets, nmax=5, mapped=True, rmax=0.4):
    depth = None if np.isinf(h) else h
    kw = dict(dn="mapped", ns=24) if mapped else {}
    over = OVERSAMPLE if mapped else 1.0
    M = lambda e: DNModel(e, mu, depth=depth, **kw)
    b = (mu - 1) / (mu + 1)
    m = M(-0.006 * b)
    kc = m.kc
    cell = HexCell(nmax=NMAX_BRANCH, kp=kc, oversample=over)
    sol = HexSolver(cell, m)
    st = sol.solve(R0=m.hex_lower_branch_guess())
    zmax = lambda s: s.grid().max()
    stop = (lambda s: s.R > rmax) if depth is None else (lambda s: s.R > rmax or -s.grid().min() > 0.8 * depth)
    br, folds = sol.continuation(st, ds=0.012 * b, steps=600, direction=-1,
                                 eps_range=(-1, max(targets) + 0.01), stop=stop)
    esn, Rsn = refine_fold(br, folds[0])
    print(f"mu {mu} h {h}: kc {kc:.5f} Hc2 {M(0).H_i**2:.5f} fold eps_sn {esn:.6f} R_sn {Rsn:.5f}",
          flush=True)
    upper = [s for s in br[folds[0]:] if s.R > Rsn]
    eu = np.array([s.eps for s in upper])
    rows = []
    for et in targets:
        if et > eu.max() + 1e-9 or et < eu.min() - 1e-9:
            print(f"  eps {et}: outside the traced branch ({eu.min():.4f}, {eu.max():.4f})")
            continue
        s0 = upper[int(np.argmin(np.abs(eu - et)))]
        mt = M(et)
        solb = HexSolver(cell, mt)
        ab = (solb.B.T @ s0.c.real) / np.sum(solb.B, axis=0)
        cellf = HexCell(nmax=nmax, kp=kc, oversample=over)
        solt = HexSolver(cellf, mt)
        a0 = np.zeros(len(solt.orbits))
        a0[:len(ab)] = ab
        pinned = solt.solve(a0=a0, tol=1e-10)
        if not pinned.converged:
            print(f"  eps {et}: not converged")
            continue
        cT1, cL1 = acoustic_speeds(pinned, QMAG)
        p1 = phonon_prediction(mt, kc)[0]
        kp, free = stress_free_kp(mt, state=pinned, tol=1e-7)
        cT, cL = acoustic_speeds(free, QMAG)
        p0 = phonon_prediction(mt, kp)[0]
        zt, zb = free.grid().max(), -free.grid().min()
        rows.append([mu, h, et, kc, kp, free.R, zt, zb, cT, cL, p0, pinned.R, cT1, cL1, p1])
        print(f"  eps {et:+.4f} kp* {kp:.5f} R {free.R:.4f} zeta {zt:.3f}/{-zb:.3f} | stress-free "
              f"cT {cT:.5f} pred {p0:.5f} ratio {cT / p0:.5f} cL/cT {cL / cT:.4f} | pinned cT {cT1:.5f} "
              f"pred {p1:.5f} ratio {cT1 / p1:.5f} cL/cT {cL1 / cT1:.4f}", flush=True)
    tag = "inf" if depth is None else f"{h:g}"
    out = Path(__file__).resolve().parents[1] / "data" / f"depth_phonons_mu{mu:g}_h{tag}_n{nmax}.npz"
    np.savez(out, columns=np.array(["mu", "h", "eps", "kc", "kp_star", "R", "zeta_max",
                                    "zeta_min_abs", "cT", "cL", "cT_pred", "R_pinned",
                                    "cT_pinned", "cL_pinned", "cT_pred_pinned"]),
             table=np.array(rows), branch_eps=np.array([s.eps for s in br]),
             branch_R=np.array([s.R for s in br]), eps_sn=esn, R_sn=Rsn, kc=kc,
             Hc2=M(0).H_i**2, mu_b=1.0, nmax=nmax, nmax_branch=NMAX_BRANCH, qmag=QMAG,
             dn="mapped" if mapped else "series", oversample=over, commit=commit())
    print("wrote", out)


if __name__ == "__main__":
    a = sys.argv[1:]
    opt = lambda k, d: (a[a.index(k) + 1] if k in a else d)
    tg = [float(x) for x in opt("--targets", "0,0.05,0.1,0.2").split(",")]
    main(float(a[0]), float(a[1]), tg, nmax=int(opt("--nmax", 5)), mapped="--series" not in a)
