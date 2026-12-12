"""Phonons of nonlinear static hexagons in the full DN model (plan stage 4; (I-3), (I-6), (I-7)).

    python scripts/dn_phonons.py MU [NMAX] [--mapped [NS DEPTH]] [--targets e1,e2,...]
        -> data/dn_phonons_muMU.npz   (NMAX default 5; with --mapped: dn_phonons_muMU_mapped.npz)

1. Continue the hexagon branch from onset (lower branch, eps < 0) through the saddle
   node onto the upper branch (pseudo-arclength in eps).
2. At target eps on the upper branch: Newton at kp = kc and at the stress-free kp*
   (energy per area minimal over the lattice constant).
3. Acoustic speeds c_T, c_L at |q| = QMAG, Gamma-point modes (E1, A1, E2, B1).

The branch is traced at NMAX_BRANCH; the target states are re-solved at NMAX (default 5),
and the speeds are also computed at max(NMAX_BRANCH, NMAX - 1) on the same lattice as an
error estimate.
QMAG = 1e-2: at smaller q a q-independent error ~1e-8 in omega^2 (truncation edge of the
basis) contaminates c = omega/q; at 1e-2 the speeds agree across nmax = 4, 5, 6 to 2e-3.

The Craig-Sulem DN series limits the amplitudes to k_c R <~ 0.08 (k_c zeta_max <~ 0.55);
targets beyond that are skipped. With --mapped the non-perturbative Fourier-Chebyshev
solver (rosensweig_ld.mapped) is used and RMAX is raised to RMAX_MAPPED.
"""

import subprocess
import sys
from pathlib import Path

import numpy as np

from rosensweig_ld.lattice import HexCell
from rosensweig_ld.dn import DNModel
from rosensweig_ld.mapped import MappedDN
from rosensweig_ld.static import HexSolver, refine_fold, stress_free_kp
from rosensweig_ld.bloch import acoustic_speeds, gamma_pattern_modes, phonon_prediction

QMAG = 1e-2
NMAX_BRANCH = 4
RMAX = 0.08
RMAX_MAPPED = 0.4
EPS_MAX_MAPPED = 0.21
OVERSAMPLE_MAPPED = 2.5  # grid oversampling against aliasing of the map coefficients


def commit():
    try:
        return subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
    except Exception:
        return "unknown"


def modes(st):
    d = {list(irr)[0]: w2[0] for w2, irr in gamma_pattern_modes(st)}
    return [d.get(k, np.nan) for k in ("E1", "A1", "E2", "B1")]


def main(mu, nmax=5, targets=None, mapped=None):
    """mapped: None (CS series) or (ns, depth) of the mapped Fourier-Chebyshev solver."""
    if mapped is None:
        kw, rmax, tag, over = {}, RMAX, "", 1.0
    else:
        kw = dict(dn="mapped", backend=MappedDN(ns=mapped[0], depth=mapped[1]))
        rmax, tag, over = RMAX_MAPPED, "_mapped", OVERSAMPLE_MAPPED

    def DNModel_(eps):
        return DNModel(eps, mu, **kw)

    b = (mu - 1) / (mu + 1)
    cell = HexCell(nmax=NMAX_BRANCH, oversample=over)
    m = DNModel_(-0.006 * b)
    sol = HexSolver(cell, m)
    st = sol.solve(R0=m.hex_lower_branch_guess())
    ds = 0.012 * b
    br, folds = sol.continuation(st, ds=ds, steps=400, direction=-1,
                                 eps_range=(-1, 0.03 if mapped is None else EPS_MAX_MAPPED), stop=lambda s: s.R > rmax)
    esn, Rsn = refine_fold(br, folds[0])
    print(f"mu {mu}: fold eps_sn {esn:.6f} R_sn {Rsn:.5f}", flush=True)
    upper = [s for s in br[folds[0]:] if s.R > Rsn]
    eu = np.array([s.eps for s in upper])
    if targets is None:
        targets = np.linspace(esn + 0.15 * abs(esn), min(eu.max(), 0.03), 5)
        suffix = ""
    else:
        suffix = "_t" + "_".join(f"{t:g}" for t in targets)
    rows = []
    for et in targets:
        s0 = upper[int(np.argmin(np.abs(eu - et)))]
        mt = DNModel_(et)
        solb = HexSolver(cell, mt)
        ab = (solb.B.T @ s0.c.real) / np.sum(solb.B, axis=0)
        cellf = HexCell(nmax=nmax, oversample=over)
        solt = HexSolver(cellf, mt)
        a0 = np.zeros(len(solt.orbits))
        a0[:len(ab)] = ab
        pinned = solt.solve(a0=a0, tol=1e-10)
        if not pinned.converged or pinned.R > rmax:
            continue
        cT1, cL1 = acoustic_speeds(pinned, QMAG)
        kp, free = stress_free_kp(mt, state=pinned, tol=1e-7)
        cT, cL = acoustic_speeds(free, QMAG)
        cT0, _ = phonon_prediction(mt, kp)
        # error estimate: same lattice, one resolution step lower
        nlo = max(NMAX_BRANCH, nmax - 1)
        sl = HexSolver(HexCell(nlo, kp, oversample=over), mt)
        al = np.zeros(len(sl.orbits))
        al[:len(ab)] = ab
        lo = sl.solve(a0=al, tol=1e-10)
        cTl, cLl = acoustic_speeds(lo, QMAG)
        md = modes(free)
        rows.append([mu, et, kp, free.R, cT, cL, pinned.R, cT1, cL1] + md
                    + [mt.omega2_B_prediction(free.R), cTl, cLl])
        print(f"  eps {et:+.5f} kp* {kp:.5f} R {free.R:.4f} | stress-free cT/cT0 {cT / cT0:.5f} "
              f"(nmax {nlo}: {cTl / cT0:.5f}) cL/cT {cL / cT:.5f} | pinned cT/0.5 {cT1 / 0.5:.5f} "
              f"cL/cT {cL1 / cT1:.5f} | modes {np.round(md, 5)} "
              f"B/pred {md[3] / mt.omega2_B_prediction(free.R):.4f}", flush=True)
    out = Path(__file__).resolve().parents[1] / "data" / f"dn_phonons_mu{mu:g}{tag}{'' if mapped is None else f'_n{nmax}'}{suffix}.npz"
    np.savez(out, columns=np.array(["mu", "eps", "kp_star", "R", "cT", "cL", "R_pinned",
                                    "cT_pinned", "cL_pinned", "w2_E1", "w2_A1", "w2_E2",
                                    "w2_B1", "w2_B1_pred", "cT_lowres", "cL_lowres"]),
             table=np.array(rows), branch_eps=np.array([s.eps for s in br]),
             branch_R=np.array([s.R for s in br]), eps_sn=esn, R_sn=Rsn,
             nmax=nmax, nmax_branch=NMAX_BRANCH, order=m.order, qmag=QMAG, commit=commit(),
             dn="series" if mapped is None else "mapped",
             ns=np.nan if mapped is None else mapped[0],
             depth=np.nan if mapped is None else mapped[1], oversample=over)
    print("wrote", out)


if __name__ == "__main__":
    args = sys.argv[1:]
    mp, tg = None, None
    if "--targets" in args:
        i = args.index("--targets")
        tg = [float(x) for x in args[i + 1].split(",")]
        args = args[:i] + args[i + 2:]
    if "--mapped" in args:
        i = args.index("--mapped")
        rest = args[i + 1:]
        mp = (int(rest[0]) if rest else 24, float(rest[1]) if len(rest) > 1 else 1.5)
        args = args[:i]
    main(float(args[0]), int(args[1]) if len(args) > 1 else 5, targets=tg, mapped=mp)
