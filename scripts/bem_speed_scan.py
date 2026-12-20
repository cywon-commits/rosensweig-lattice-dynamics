"""Long-wave sound speeds along a stored BEM hexagon branch (check of the near-fold softening).

    python scripts/bem_speed_scan.py BRANCH.npz OUT.jsonl --idx i1,i2,... [--n N --p P] [--free]

For each stored state i of the branch (kp = kc): re-solve, then c_T, c_L from the long-wave
elasticity (rosensweig_ld.bem.static.long_wave_speeds).  One JSON line per state is appended to
OUT as soon as it is done.
--n/--p   evaluate on another mesh: the stored surface is interpolated (periodic images, cubic)
          onto the new mesh and re-converged there (resolution check).
--free    relax the lattice wavenumber first (stress_free_kp, from --kp0) and report the speeds at kp*.
"""
import argparse
import json
import time

import numpy as np

from rosensweig_ld.bem.mesh import HexMesh
from rosensweig_ld.bem.static import BEMHex, long_wave_speeds, stress_free_kp


def transfer(m_old, u_old, m_new):
    """Surface of the old mesh interpolated to the orbit representatives of the new one."""
    from scipy.interpolate import CloughTocher2DInterpolator
    z = m_old.E @ u_old
    xy = m_old.mesh.xy
    a = m_old.mesh.lat.a
    pts, val = [], []
    for i in (-1, 0, 1):
        for j in (-1, 0, 1):
            pts.append(xy + i * a[0] + j * a[1])
            val.append(z)
    f = CloughTocher2DInterpolator(np.vstack(pts), np.concatenate(val))
    return f(m_new.mesh.xy[m_new.rep])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("branch")
    ap.add_argument("out")
    ap.add_argument("--idx", required=True)
    ap.add_argument("--n", type=int, default=None)
    ap.add_argument("--p", type=float, default=None)
    ap.add_argument("--free", action="store_true")
    ap.add_argument("--kp0", type=float, default=1.0, help="start of the kp relaxation (--free)")
    a = ap.parse_args()
    d = np.load(a.branch, allow_pickle=True)
    mu, n0, p0 = float(d["mu"]), int(d["n"]), float(d["p"])
    n, p = a.n or n0, a.p or p0
    for i in [int(t) for t in a.idx.split(",")]:
        t0 = time.time()
        e, y = float(d["eps"][i]), d["y"][i]
        mesh = HexMesh(n, p)
        u, lam = y[:-1], y[-1]
        if (n, p) != (n0, p0):
            u = transfer(BEMHex(HexMesh(n0, p0), mu=mu, eps=e), u, BEMHex(mesh, mu=mu, eps=e))

        def mk(ms, e=e):
            return BEMHex(ms, mu=mu, eps=e)

        rec = dict(i=i, eps=e, mu=mu, n=n, p=p, free=a.free)
        try:
            kp = 1.0
            if a.free:
                kp, yy, _ = stress_free_kp(mk(mesh), u, kp0=a.kp0)
                u, lam = yy[:-1], yy[-1]
            r = long_wave_speeds(mk, mesh, u, kp, lam=lam)
            c2T = (r["d2E_shear"] / 4 - kp * r["dE"] / 4) / r["m"]
            c2L = ((kp**2 * r["d2E"] + r["d2E_shear"]) / 4 - kp * r["dE"] / 2) / r["m"]
            base = mk(mesh)
            zf = base.E @ r["y"][:-1]
            rec.update(kp=kp, R=float(base.R(r["y"][:-1], kp)), zmax=float(zf.max()), E=r["E"], dE=r["dE"],
                       d2E=r["d2E"], d2E_shear=r["d2E_shear"], m=r["m"], cT2=float(c2T), cL2=float(c2L))
        except Exception as ex:  # keep going: one failed state must not stop the scan
            rec.update(error=repr(ex))
        rec["seconds"] = round(time.time() - t0, 1)
        with open(a.out, "a") as fh:
            fh.write(json.dumps(rec) + "\n")
        print(rec, flush=True)


if __name__ == "__main__":
    main()
