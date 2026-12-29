"""Viscous crossover (I-5) on nonlinear static hexagons of the full DN model.

    python scripts/dn_viscous.py MU EPS [--mapped] [--q 0.01] [--nmax 4]
        -> data/dn_viscous_muMU_epsEPS.npz

The state (lattice pinned at k_c) is continued from onset to the upper branch at EPS.
The Bloch wavevector is held fixed (|q| = 0.01 along Gamma-M, where the inviscid speeds
are accurate to 1e-3) and the viscosity nu = c q / Q is varied to scan Q. The transverse
and longitudinal phonons are found from rho w^2 dzeta = G [U'' + dZ(w)] dzeta
(viscous.viscous_bloch_root: curved-state inertia and elasticity, flat-layer viscous
impedance on every plane wave). With c the inviscid Bloch speed at the same q, the roots
are compared with the one-mode projection (viscous.projected_root) and with the universal
equation Omega^2 + 4 i Omega + 4 [sqrt(1 - i Omega) - 1] = Q^2,
Omega = w / (nu kc^2). Below Q_c both overdamped roots are followed.
"""

import subprocess
import sys
from pathlib import Path

import numpy as np

from rosensweig_ld.lattice import HexCell
from rosensweig_ld.dn import DNModel
from rosensweig_ld.static import HexSolver
from rosensweig_ld.bloch import acoustic_speeds
from rosensweig_ld.viscous import universal_roots, viscous_bloch_root, projected_root

QS = [0.1, 0.3, 0.5, 0.7, 0.9, 1.5, 3.0, 6.0]


def commit():
    try:
        return subprocess.check_output(["git", "rev-parse", "HEAD"], text=True,
                                       cwd=Path(__file__).resolve().parent).strip()
    except Exception:
        return "unknown"


def upper_state(mu, eps, mapped, nmax):
    kw = dict(dn="mapped", ns=24) if mapped else {}
    over = 2.5 if mapped else 1.0
    b = (mu - 1) / (mu + 1)
    m = DNModel(-0.006 * b, mu, **kw)
    cell = HexCell(nmax=4, oversample=over)
    sol = HexSolver(cell, m)
    st = sol.solve(R0=m.hex_lower_branch_guess())
    br, folds = sol.continuation(st, ds=0.012 * b, steps=600, direction=-1,
                                 eps_range=(-1, eps + 0.01), stop=lambda s: s.R > 0.4)
    up = br[folds[0]:]
    s0 = up[int(np.argmin([abs(s.eps - eps) for s in up]))]
    mt = DNModel(eps, mu, **kw)
    solb = HexSolver(cell, mt)
    ab = (solb.B.T @ s0.c.real) / np.sum(solb.B, axis=0)
    sf = HexSolver(HexCell(nmax=nmax, oversample=over), mt)
    a0 = np.zeros(len(sf.orbits))
    a0[:len(ab)] = ab
    st = sf.solve(a0=a0, tol=1e-10)
    assert st.converged
    return st


def main(mu, eps, mapped, qm, nmax):
    st = upper_state(mu, eps, mapped, nmax)
    cell = st.cell
    print(f"mu {mu} eps {eps} R {st.R:.4f} ({'mapped' if mapped else 'series'}, nmax {nmax})", flush=True)
    qh = np.array([1.0, 0.0])            # Gamma-M direction of the cell
    qp = np.array([0.0, 1.0])
    rows = []
    cT, cL = acoustic_speeds(st, qm)
    for br, d, c in (("T", qp, cT), ("L", qh, cL)):
        track = 1j * (cell.G @ d) * st.c
        print(f"  {br}: c {c:.5f}", flush=True)
        for Q in QS:
            nu = c * qm / Q
            for Om_u in universal_roots(Q):
                if Om_u.real < -1e-12:
                    continue                           # +-Re pair: keep Re >= 0
                # one-mode projection (curved mass, flat impedance on every harmonic of the
                # mode), started from the universal root; it then seeds the Bloch root
                Om_p = projected_root(st, qm * qh, nu, track, Om_u * nu, c) / nu
                w, ov = viscous_bloch_root(st, qm * qh, nu, Om_p * nu, track)
                Om = w / nu
                rows.append([mu, eps, st.R, nu, br, qm, c, Q, Om_u.real, Om_u.imag,
                             Om.real, Om.imag, ov, Om_p.real, Om_p.imag])
                print(f"  {br} nu {nu:.5f} Q {Q:.3f}: Omega {Om:.5f} universal {Om_u:.5f} "
                      f"diff {abs(Om - Om_u):.1e} | projected {Om_p:.5f} diff {abs(Om - Om_p):.1e} "
                      f"overlap {ov:.4f}", flush=True)
    t = np.array([[r[0], r[1], r[2], r[3], 0.0 if r[4] == "T" else 1.0] + r[5:] for r in rows], float)
    out = Path(__file__).resolve().parents[1] / "data" / f"dn_viscous_mu{mu:g}_eps{eps:g}.npz"
    np.savez(out, table=t, columns=np.array(["mu", "eps", "R", "nu", "branch_L", "q", "c", "Q",
                                             "Omega_univ_re", "Omega_univ_im", "Omega_re",
                                             "Omega_im", "overlap", "Omega_proj_re",
                                             "Omega_proj_im"]),
             nmax=nmax, dn="mapped" if mapped else "series", commit=commit(),
             note="viscous part: flat-layer impedance on every plane wave; inertia and elasticity "
                  "of the curved state (DN). Lattice pinned at k_c = 1. branch_L = 1: longitudinal.")
    d = np.abs((t[:, 10] + 1j * t[:, 11]) - (t[:, 8] + 1j * t[:, 9]))
    dr = np.abs((t[:, 10] + 1j * t[:, 11]) - (t[:, 14] + 1j * t[:, 15]))
    print(f"wrote {out}: {len(t)} roots, median |dOmega| {np.median(d):.1e}, max {d.max():.1e}; "
          f"one-mode projection: median {np.median(dr):.1e}, max {dr.max():.1e}")


if __name__ == "__main__":
    a = sys.argv[1:]
    opt = lambda k, dflt: (a[a.index(k) + 1] if k in a else dflt)
    main(float(a[0]), float(a[1]), "--mapped" in a,
         float(opt("--q", 0.01)), int(opt("--nmax", 4)))
