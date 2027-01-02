"""Mesh check of the Hellmann-Feynman sound speeds of one saved upper-branch state.

    python scripts/bem_speed_mesh_check.py BRANCH.npz EPS n1,p1 [n2,p2 ...]
        -> data/bem_speed_mesh_check_muMU_epsEPS.jsonl (one line per mesh, appended)

The state of the branch file nearest to EPS after its last fold is moved to each mesh by P2
interpolation, relaxed there at the same eps and kp, and its speeds are computed with
long_wave_speeds(method="hf") (de = dkp = 0.005, eta = 0.002).

The smooth part of the Green's function is tabulated once per lattice deformation for the full
height of the spike and reused (in memory and in $BEM_TABLE_CACHE) for the lower surfaces of the
energy path integral. The tables of different height share their grid points, so this changes
nothing but the run time.
"""
import hashlib
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

from rosensweig_ld.bem import dn, green as dn_green
from rosensweig_ld.bem.mesh import HexMesh, interpolate
from rosensweig_ld.bem.static import BEMHex, long_wave_speeds

ROOT = Path(__file__).resolve().parents[1]
_get_table = dn.get_table


def one_table_per_lattice(span):
    cache = Path(os.environ.get("BEM_TABLE_CACHE", "/tmp/bem_tables"))
    cache.mkdir(parents=True, exist_ok=True)
    ew = dn_green.ewald

    def ewald(lat, P, q=None, xi=None, **kw):
        f = cache / (hashlib.sha1(repr((lat.key, q, xi)).encode() + P.tobytes()).hexdigest() + ".npz")
        if f.exists():
            z = np.load(f)
            return z["G"], z["g"]
        G, g = ew(lat, P, q=q, xi=xi, **kw)
        tmp = f.with_suffix(f".{os.getpid()}.npz")
        np.savez(tmp, G=G, g=g)
        tmp.rename(f)
        return G, g

    dn_green.ewald = ewald
    dn.get_table = lambda lat, zspan, h=0.1, q=None: _get_table(lat, max(zspan, span), h, q)


def main(branch, eps, meshes):
    d = np.load(branch)
    mu, n0, p0 = float(d["mu"]), int(d["n"]), float(d["p"])
    first = int(d["folds"][-1]) if len(d["folds"]) else 0
    i = first + int(np.argmin(np.abs(d["eps"][first:] - eps)))
    e, y = float(d["eps"][i]), d["y"][i]
    src = BEMHex(HexMesh(n0, p0), mu=mu, eps=e)
    z = src.E @ y[:-1]
    one_table_per_lattice(1.02 * (z.max() - z.min()))
    commit = subprocess.check_output(["git", "rev-parse", "HEAD"], text=True, cwd=ROOT).strip()
    out = ROOT / "data" / f"bem_speed_mesh_check_mu{mu:g}_eps{eps:g}.jsonl"
    print(f"state {i}: eps {e:.6f} R {float(d['R'][i]):.6f}", flush=True)
    for n, p in meshes:
        t0 = time.time()
        mesh = HexMesh(n, p)

        def mk(ms):
            return BEMHex(ms, mu=mu, eps=e)

        m = mk(mesh)
        u = y[:-1] if (n, p) == (n0, p0) else interpolate(src.mesh, src.E @ y[:-1], mesh.xy)[m.rep]
        r = long_wave_speeds(mk, mesh, u, 1.0, lam=y[-1], verbose=True)
        yy = r.pop("y")
        row = dict(mu=mu, eps=e, n=n, p=p, R=m.R(yy[:-1], 1.0), zmax=float((m.E @ yy[:-1]).max()),
                   **{k: (v if isinstance(v, str) else float(v)) for k, v in r.items()},
                   seconds=round(time.time() - t0), commit=commit)
        with open(out, "a") as f:
            f.write(json.dumps(row) + "\n")
        print(json.dumps(row), flush=True)


if __name__ == "__main__":
    a = sys.argv[1:]
    main(a[0], float(a[1]), [(int(s.split(",")[0]), float(s.split(",")[1])) for s in a[2:]])
