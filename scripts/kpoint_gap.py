"""K-point Dirac triplet on forced C3v states of the DN model (paper II input).

    python scripts/kpoint_gap.py MU EPS [--nmax 4] [--mapped] [--lower] [--kp KP] [--hmax 0.5] [--steps 12]
        -> data/kpoint_gap_muMU_epsEPS_nNMAX.npz

The state is on the upper (stable) branch at EPS, or with --lower the lower-branch hexagon
(small R, for the O(R) limit); the lattice wavenumber is k_c = 1 or --kp (e.g. the stress-free
k* of paper II's states). A B-type pressure p = h (i on G_1, G_2, G_3; c.c. on -G) on the first star breaks C6v to
C3v and sets the triad phase Theta != 0 (static.Forced, HexSolver(sector="C3v")). h is
raised in steps (in units of R omega_B^2 of the unforced state, up to --hmax) by natural
continuation. At each state: Theta, R, and the three lowest omega^2 at K = kp/sqrt3
(cos 30, sin 30) (the Dirac triplet: largest weight on the three plane waves |K + G| = kp/sqrt3; the lowest
levels at K belong to the 2 kappa shell, near k_c, and are not it).
Compared with the three-wave form omega_n^2 = d - 2 t cos((Theta + 2 pi n)/3): t0 from the
unforced splitting (doublet - singlet = 3 t0), d from the mean of the triplet, and the gap
between the upper two against 2 sqrt3 t sin(Theta/3) (with t = t0, and with t refitted at
each Theta from the triplet itself: sum of squared level differences = 18 t^2).
"""

import subprocess
import sys
import time
from pathlib import Path

import numpy as np

from rosensweig_ld.lattice import HexCell
from rosensweig_ld.dn import DNModel
from rosensweig_ld.static import HexSolver, Forced, theta
from rosensweig_ld import t_K_prediction, beta
from rosensweig_ld.bloch import bloch_eigs, gamma_pattern_modes


def commit():
    try:
        return subprocess.check_output(["git", "rev-parse", "--short", "HEAD"],
                                       cwd=Path(__file__).resolve().parent, text=True).strip()
    except Exception:
        return "unknown"


def first_star_B(cell):
    p = np.zeros(cell.K, complex)
    for mn in ((1, 0), (0, 1), (-1, -1)):
        p[cell.pos[mn]] = 1j
        p[cell.pos[(-mn[0], -mn[1])]] = -1j
    return p


def triplet(state, shell=1.0, ret_weight=False):
    """The three K-point levels with the largest weight on the plane waves |K + G| = shell
    kp/sqrt3 (shell 1: the Dirac triplet of the O(R) theory; shell 2: the 2 kappa triplet,
    which lies near k_c and is the lowest at K)."""
    cell = state.cell
    kp = cell.kp
    K = kp / np.sqrt(3) * np.array([np.cos(np.pi / 6), np.sin(np.pi / 6)])
    w2, V, _, _ = bloch_eigs(state, K, vectors=True)
    kq = np.linalg.norm(cell.G + K, axis=1)
    on = np.abs(kq - shell * kp / np.sqrt(3)) < 1e-8 * kp
    wt = np.sum(np.abs(V[on]) ** 2, axis=0) / np.sum(np.abs(V) ** 2, axis=0)
    idx = np.sort(np.argsort(wt)[-3:])
    o = np.argsort(np.real(w2[idx]))
    if ret_weight:
        return np.real(w2[idx])[o], wt[idx][o]
    return np.real(w2[idx])[o]


def six_levels(state):
    """The six K-point pattern levels: largest weight on the two triplets |K + G| = kappa, 2 kappa."""
    cell = state.cell
    kp = cell.kp
    K = kp / np.sqrt(3) * np.array([np.cos(np.pi / 6), np.sin(np.pi / 6)])
    w2, V, _, _ = bloch_eigs(state, K, vectors=True)
    kq = np.linalg.norm(cell.G + K, axis=1)
    on = (np.abs(kq - kp / np.sqrt(3)) < 1e-8 * kp) | (np.abs(kq - 2 * kp / np.sqrt(3)) < 1e-8 * kp)
    wt = np.sum(np.abs(V[on]) ** 2, axis=0) / np.sum(np.abs(V) ** 2, axis=0)
    idx = np.argsort(wt)[-6:]
    return np.sort(np.real(w2[idx]))


def main(mu, eps, nmax, mapped, hmax, steps, lower=False, kp=1.0):
    kw = dict(dn="mapped", ns=24) if mapped else {}
    M = lambda e: DNModel(e, mu, **kw)
    model = M(eps)
    cell = HexCell(nmax=nmax, kp=kp, oversample=2.5 if mapped else 1.0)
    # upper (stable) branch: lower-branch state just below onset, continued through the fold
    b = (mu - 1) / (mu + 1)
    m0 = M(-0.006 * b)
    s0 = HexSolver(cell, m0)
    st = s0.solve(R0=m0.hex_lower_branch_guess())
    assert st.converged, "lower-branch hexagon not found"
    if lower:
        sb = HexSolver(cell, model).solve(R0=model.hex_lower_branch_guess())
        assert sb.converged
    else:
        br, folds = s0.continuation(st, ds=0.012 * b, steps=800, direction=-1,
                                    eps_range=(-1, max(eps, m0.eps) + 0.01), stop=lambda s: s.R > 0.4)
        assert folds, "no fold on the branch"
        up = br[folds[0]:]
        sb = up[int(np.argmin([abs(x.eps - eps) for x in up]))]
    model = M(sb.eps)
    eps = sb.eps
    s6 = HexSolver(cell, model)
    st6 = s6.solve(a0=s6.project(sb.c))
    assert st6.converged, "unforced hexagon not found"
    R0 = st6.R
    wB2 = {list(irr)[0]: w2 for w2, irr in gamma_pattern_modes(st6)}["B1"][0]
    tr0, wt0 = triplet(st6, ret_weight=True)
    tr2 = triplet(st6, shell=2.0)
    # Theta = 0: singlet d - 2t and doublet d + t; the doublet is the closer pair
    # (t > 0: singlet below; t < 0: singlet above)
    d0 = tr0.mean()
    split0 = tr0[1] - tr0[0], tr0[2] - tr0[1]
    if split0[1] < split0[0]:
        t0 = ((tr0[2] + tr0[1]) / 2 - tr0[0]) / 3
    else:
        t0 = -(tr0[2] - (tr0[0] + tr0[1]) / 2) / 3
    print(f"mu {mu} eps {eps} nmax {nmax} {'mapped' if mapped else 'series'}: R {R0:.4f} "
          f"omega_B^2 {wB2:.5f} K triplet {np.round(tr0, 6)} (splits {split0[0]:.2e}, {split0[1]:.2e}) "
          f"t0 {t0:.5f} (O(R) theory {t_K_prediction(R0, eps, beta(mu)):.5f}); shell weights "
          f"{np.round(wt0, 3)}; 2 kappa triplet {np.round(tr2, 6)}", flush=True)
    # paper II's convention: the doublet of the upper group of the six pattern levels at K
    six0 = six_levels(st6)
    up0 = six0[3:]
    jd = int(np.argmin(np.diff(up0)))            # the degenerate pair (jd, jd + 1) of the upper three
    print(f"  six K levels {np.round(six0, 6)}; upper-group doublet {np.round(up0[jd:jd + 2], 6)}", flush=True)
    s3 = HexSolver(cell, Forced(model, 0 * first_star_B(cell)), sector="C3v")
    a = s3.project(st6.c)
    rows = [[0.0, 0.0, R0, *tr0, 0.0, 0.0, t0, t0, up0[jd + 1] - up0[jd], *six0]]
    hs = np.linspace(0, hmax, steps + 1)[1:]
    for hh in hs:
        h = hh * R0 * wB2
        sf = HexSolver(cell, Forced(model, h * first_star_B(cell)), sector="C3v")
        st = sf.solve(a0=a, tol=1e-11)
        if not st.converged:
            print(f"  h {hh:.3f}: Newton failed (fold in h?), stop", flush=True)
            break
        a = sf.project(st.c)
        Th = theta(st)
        tr = triplet(st)
        # the Dirac pair: the upper two levels for t > 0, the lower two for t < 0
        gap = tr[2] - tr[1] if t0 > 0 else tr[1] - tr[0]
        six = six_levels(st)
        gap_up = six[3 + jd + 1] - six[3 + jd]
        tfit = np.sqrt(((tr[0] - tr[1]) ** 2 + (tr[1] - tr[2]) ** 2 + (tr[0] - tr[2]) ** 2) / 18)
        pred0 = 2 * np.sqrt(3) * abs(t0) * np.sin(abs(Th) / 3)
        predf = 2 * np.sqrt(3) * tfit * np.sin(abs(Th) / 3)
        rows.append([hh, Th, st.R, *tr, gap, pred0, tfit, predf, gap_up, *six])
        print(f"  h {hh:.3f} R omega_B^2: Theta {Th:+.4f} R {st.R:.4f} triplet {np.round(tr, 6)} "
              f"gap {gap:.3e} pred(t0) {pred0:.3e} ratio {gap / pred0 if pred0 else np.nan:.4f} | "
              f"t_fit {tfit:.5f} ratio {gap / predf if predf else np.nan:.4f} | upper-group doublet split {gap_up:.4e} "
              f"(per Theta {gap_up / Th:.4f})", flush=True)
    tag = ("_mapped" if mapped else "") + ("_lower" if lower else "") + (f"_kp{kp:g}" if kp != 1.0 else "")
    out = (Path(__file__).resolve().parents[1] / "data"
           / f"kpoint_gap_mu{mu:g}_eps{eps:g}_n{nmax}{tag}.npz")
    np.savez(out, table=np.array(rows),
             columns=np.array(["h_over_RwB2", "Theta", "R", "w2_0", "w2_1", "w2_2", "gap",
                               "gap_pred_t0", "t_fit", "gap_pred_tfit", "gap_upper_doublet",
                               "six_0", "six_1", "six_2", "six_3", "six_4", "six_5"]),
             mu=mu, eps=eps, nmax=nmax, kp=kp, dn="mapped" if mapped else "series", R0=R0, omega_B2=wB2,
             t0=t0, d0=d0, split0=np.array(split0), commit=commit(),
             note="K-point triplet on forced C3v states (B pressure on the first star); "
                  "gap = the Dirac pair (upper two levels for t0 > 0, lower two for t0 < 0); split of the "
                  "pair at Theta = 0 (numerical floor) in split0; prediction 2 sqrt3 t sin(|Theta|/3)")
    print("wrote", out)


if __name__ == "__main__":
    a = sys.argv[1:]
    opt = lambda k, d: (a[a.index(k) + 1] if k in a else d)
    t = time.time()
    main(float(a[0]), float(a[1]), int(opt("--nmax", 4)), "--mapped" in a,
         float(opt("--hmax", 0.5)), int(opt("--steps", 12)), "--lower" in a,
         float(opt("--kp", 1.0)))
    print(f"{time.time() - t:.0f}s")
