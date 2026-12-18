"""Static hexagons and long-wave phonons on the BEM mesh (plan stage 4, tip-dominated mu_r).

    python scripts/bem_hexagons.py branch MU EPS0 [--n N] [--p P] [--ds DS] [--dir D]
                                   [--emin E] [--emax E] [--start FILE.npy]
        -> data/bem_branch_muMU_nN_pP[_dD].npz
    python scripts/bem_hexagons.py speeds BRANCH.npz e1,e2,...
        -> data/bem_speeds_muMU_nN_pP.npz

branch: pseudo-arclength continuation in eps at kp = kc = 1 (C6v-reduced BEM, P2 weak-form
tension, Newton-Krylov with an FD-Jacobian preconditioner). The start is a saved BEM state
(--start: (u, lam) at the orbit representatives) or the state nearest EPS0 of a mapped
Fourier branch (--mapped: npz with eps and HexCell(4) coefficients c).
speeds: c_T, c_L from the long-wave elasticity of the relaxed lattice,
    m c_T^2 = E_sh''/4 - kp E'/4,  m c_L^2 = (kp^2 E'' + E_sh'')/4 - kp E'/2,
E(kp) energy per area, E_sh pure-shear energy (C2v-relaxed), m the translation mass.
"""

import argparse
import subprocess
from pathlib import Path

import numpy as np

from rosensweig_ld.bem.mesh import HexMesh
from rosensweig_ld.bem.static import BEMHex, long_wave_speeds

DATA = Path(__file__).resolve().parents[1] / "data"


def commit():
    try:
        return subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
    except Exception:
        return "unknown"


def folds_now(E):
    s = np.sign(np.diff(E))
    return [i + 1 for i in range(len(s) - 1) if s[i] != s[i + 1]]


def run_branch(a):
    m = BEMHex(mu=a.mu, eps=a.eps0, n=a.n, p=a.p)
    if a.start:
        y0 = np.load(a.start)
        u0, lam0 = y0[:m.M], y0[m.M]
    else:
        from rosensweig_ld.lattice import HexCell
        d = np.load(a.mapped)
        i = int(np.argmin(np.abs(d["eps"] - a.eps0)))
        m.set_eps(float(d["eps"][i]))
        a.eps0 = float(d["eps"][i])
        u0, lam0 = m.from_fourier(HexCell(4, oversample=2.5), d["c"][i]), 0.0
    y, ok, _ = m.solve(u0, 1.0, lam0=lam0)
    if not ok:
        raise SystemExit("start state did not converge")
    tag = f"mu{a.mu:g}_n{a.n}_p{a.p:g}_d{a.dir:+d}"
    out = DATA / f"bem_branch_{tag}.npz"

    def save(br):
        E = np.array([e for e, _ in br])
        Y = np.array([v for _, v in br])
        np.savez(out, eps=E, y=Y, R=np.array([m.R(v[:-1], 1.0) for v in Y]),
                 zmax=np.array([(m.E @ v[:-1]).max() for v in Y]),
                 zmin=np.array([(m.E @ v[:-1]).min() for v in Y]), folds=folds_now(E),
                 mu=a.mu, n=a.n, p=a.p, kp=1.0, xy_rep=m.mesh.xy[m.rep], commit=commit())

    br, folds = m.continuation(y, a.eps0, 1.0, ds=a.ds, steps=400, direction=a.dir,
                               eps_range=(a.emin, a.emax), verbose=1, save=save)
    save(br)
    print("folds at", [br[i][0] for i in folds], "->", out)


def run_speeds(a):
    d = np.load(a.branch)
    mu, n, p = float(d["mu"]), int(d["n"]), float(d["p"])
    rows = []
    # upper branch only: the part after the last fold
    first = int(d["folds"][-1]) if "folds" in d.files and len(d["folds"]) else 0
    for et in [float(t) for t in a.targets.split(",")]:
        i = first + int(np.argmin(np.abs(d["eps"][first:] - et)))
        e, y = float(d["eps"][i]), d["y"][i]
        mesh = HexMesh(n, p)

        def mk(ms, e=e):
            return BEMHex(ms, mu=mu, eps=e)

        r = long_wave_speeds(mk, mesh, y[:-1], 1.0, lam=y[-1])
        R = mk(mesh).R(r["y"][:-1], 1.0)
        rows.append([e, R, r["E"], r["dE"], r["d2E"], r["d2E_shear"], r["m"], r["cT"], r["cL"]])
        print(f"eps {e:+.5f} R {R:.5f} cT {r['cT']:.5f} cL {r['cL']:.5f}", flush=True)
    rows = np.array(rows)
    out = DATA / f"bem_speeds_mu{mu:g}_n{n}_p{p:g}.npz"
    np.savez(out, cols=["eps", "R", "E", "dE_dkp", "d2E_dkp2", "d2E_shear", "m", "cT", "cL"],
             table=rows, mu=mu, n=n, p=p, kp=1.0, commit=commit())
    print("->", out)
    return rows


def main():
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers(dest="cmd", required=True)
    b = sp.add_parser("branch")
    b.add_argument("mu", type=float)
    b.add_argument("eps0", type=float)
    b.add_argument("--n", type=int, default=16)
    b.add_argument("--p", type=float, default=1.4)
    b.add_argument("--ds", type=float, default=0.02)
    b.add_argument("--dir", type=int, default=1)
    b.add_argument("--emin", type=float, default=-0.3)
    b.add_argument("--emax", type=float, default=0.21)
    b.add_argument("--start", default=None)
    b.add_argument("--mapped", default=None, help="mapped branch npz with eps, c")
    s = sp.add_parser("speeds")
    s.add_argument("branch")
    s.add_argument("targets")
    a = ap.parse_args()
    run_branch(a) if a.cmd == "branch" else run_speeds(a)


if __name__ == "__main__":
    main()
