"""Speeds and Gamma modes of stress-free hexagons close to the saddle node (mapped DN).

    python scripts/dn_free_speeds.py MU NMAX OUT.jsonl EPS_START KP_START R_START e1,e2,...

The states are followed in eps from EPS_START (first-star amplitude guess R_START on the upper branch at KP_START)
down the list e1 > e2 > ... of fields, each warm-started from the previous one.  At every field
the stress-free lattice wave number kp* is found from the energy per area at five kp (half-width
2e-3, parabola fit; a second scan if the minimum falls outside the window) instead of the finite-difference Newton iteration of
static.stress_free_kp, which stalls near the fold.  Each result is written at once.
"""
import json
import sys
import time

import numpy as np

from rosensweig_ld.lattice import HexCell
from rosensweig_ld.dn import DNModel
from rosensweig_ld.mapped import MappedDN
from rosensweig_ld.static import HexSolver
from rosensweig_ld.bloch import acoustic_speeds, gamma_pattern_modes

QMAG, OVER = 1e-2, 2.5


def solve_at(model, nmax, kp, a):
    sol = HexSolver(HexCell(nmax=nmax, kp=kp, oversample=OVER), model)
    st = sol.solve(a0=a, tol=1e-10, maxit=40)
    return st, (sol.B.T @ st.c.real) / np.sum(sol.B, axis=0)


def kp_scan(model, nmax, kp0, a, hw):
    ks = kp0 + hw * np.linspace(-1, 1, 5)
    E, ok = [], []
    for k in ks:
        st, _ = solve_at(model, nmax, k, a)
        good = st.converged and st.R > 0.5 * a[0]
        E.append(st.energy() if good else np.nan)
        ok.append(good)
    ok = np.array(ok)
    if ok.sum() < 3:
        return None, ks, E
    c = np.polyfit(ks[ok], np.array(E)[ok], 2)
    return (-c[1] / (2 * c[0]) if c[0] > 0 else None), ks, E


def main(mu, nmax, out, eps0, kp0, R0, targets):
    kw = dict(dn="mapped", backend=MappedDN(ns=24, depth=1.5))
    t0 = time.time()
    m = DNModel(eps0, mu, **kw)
    sol = HexSolver(HexCell(nmax=nmax, kp=kp0, oversample=OVER), m)
    st = sol.solve(R0=R0, tol=1e-10)
    a = (sol.B.T @ st.c.real) / np.sum(sol.B, axis=0)
    print(f"start eps {eps0} kp {kp0} R {st.R:.4f} converged {st.converged} ({time.time() - t0:.0f} s)", flush=True)
    kp = kp0
    for et in targets:
        mt = DNModel(et, mu, **kw)
        rec = dict(mu=mu, eps=et, nmax=nmax)
        k2, ks, E = kp_scan(mt, nmax, kp, a, 2e-3)
        k1 = k2
        if k2 is None or abs(k2 - kp) > 0.01:
            rec.update(failed="kp scan", kp_tried=list(ks), E=[float(e) for e in E])
        else:
            if abs(k2 - kp) > 2e-3:      # minimum outside the scanned window: scan again around it
                k2, ks, E = kp_scan(mt, nmax, k1, a, 2e-3)
            if k2 is None:
                rec.update(failed="second kp scan", kp_tried=list(ks), E=[float(e) for e in E])
            else:
                st, a_new = solve_at(mt, nmax, k2, a)
                if not st.converged or st.R < 0.5 * a[0]:
                    rec.update(failed="final solve", kp=k2)
                else:
                    cT, cL = acoustic_speeds(st, QMAG)
                    md = {list(irr)[0]: float(w2[0]) for w2, irr in gamma_pattern_modes(st)}
                    rec.update(kp=float(k2), kp_first_pass=float(k1), R=float(st.R), cT=float(cT), cL=float(cL),
                               w2_A1=md.get("A1"), w2_E2=md.get("E2"), w2_B1=md.get("B1"))
                    a, kp = a_new, k2
        rec["seconds"] = time.time() - t0
        print(json.dumps(rec), flush=True)
        with open(out, "a") as fh:
            fh.write(json.dumps(rec) + "\n")
        if "failed" in rec:
            break


if __name__ == "__main__":
    main(float(sys.argv[1]), int(sys.argv[2]), sys.argv[3], float(sys.argv[4]), float(sys.argv[5]),
         float(sys.argv[6]), [float(x) for x in sys.argv[7].split(",")])
