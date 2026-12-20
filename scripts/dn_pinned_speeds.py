"""Speeds and Gamma modes of hexagons on the lattice pinned at k_c, close to the saddle node.

    python scripts/dn_pinned_speeds.py MU NMAX OUT.jsonl e1,e2,...   (eps - eps_sn of the targets)

Same branch continuation as dn_phonons.py (mapped DN, nmax 4); the target states are re-solved at
NMAX on the lattice kp = k_c only (no stress-free search), and each result is written at once.
"""
import json
import sys
import time

import numpy as np

from rosensweig_ld.lattice import HexCell
from rosensweig_ld.dn import DNModel
from rosensweig_ld.mapped import MappedDN
from rosensweig_ld.static import HexSolver, refine_fold
from rosensweig_ld.bloch import acoustic_speeds, gamma_pattern_modes

QMAG, NB, OVER = 1e-2, 4, 2.5


def main(mu, nmax, out, offsets):
    kw = dict(dn="mapped", backend=MappedDN(ns=24, depth=1.5))
    b = (mu - 1) / (mu + 1)
    t0 = time.time()
    cell = HexCell(nmax=NB, oversample=OVER)
    m = DNModel(-0.006 * b, mu, **kw)
    sol = HexSolver(cell, m)
    st = sol.solve(R0=m.hex_lower_branch_guess())
    br, folds = sol.continuation(st, ds=0.012 * b, steps=400, direction=-1, eps_range=(-1, 0.0),
                                 stop=lambda s: s.R > 0.2)
    esn, Rsn = refine_fold(br, folds[0])
    print(f"fold eps_sn {esn:.6f} R_sn {Rsn:.5f}  ({time.time() - t0:.0f} s)", flush=True)
    upper = [s for s in br[folds[0]:] if s.R > Rsn]
    eu = np.array([s.eps for s in upper])
    for d in offsets:
        et = esn + d
        s0 = upper[int(np.argmin(np.abs(eu - et)))]
        mt = DNModel(et, mu, **kw)
        solb = HexSolver(cell, mt)
        ab = (solb.B.T @ s0.c.real) / np.sum(solb.B, axis=0)
        rec = dict(mu=mu, eps=et, eps_minus_fold_nmax4=d, eps_sn_nmax4=esn)
        for n in (NB, nmax):
            solt = HexSolver(HexCell(nmax=n, oversample=OVER), mt)
            a0 = np.zeros(len(solt.orbits))
            a0[:len(ab)] = ab
            p = solt.solve(a0=a0, tol=1e-10)
            if not p.converged or p.R < Rsn * 0.98:
                rec[f"n{n}"] = None
                continue
            cT, cL = acoustic_speeds(p, QMAG)
            md = {list(irr)[0]: float(w2[0]) for w2, irr in gamma_pattern_modes(p)}
            rec[f"n{n}"] = dict(R=float(p.R), cT=float(cT), cL=float(cL), w2_A1=md.get("A1"), w2_E2=md.get("E2"))
        rec["seconds"] = time.time() - t0
        print(json.dumps(rec), flush=True)
        with open(out, "a") as fh:
            fh.write(json.dumps(rec) + "\n")


if __name__ == "__main__":
    main(float(sys.argv[1]), int(sys.argv[2]), sys.argv[3], [float(x) for x in sys.argv[4].split(",")])
