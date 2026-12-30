"""Dirac mass at the K point: first- and second-order three-wave couplings.

    python scripts/kpoint_ring.py MU EPS1,EPS2,... [--nmax 4]
        -> data/kpoint_ring_muMU.npz

On lower-branch hexagons (small R, DN model) the Dirac triplet at K (plane waves
|K + G| = kp/sqrt3) behaves as a three-site ring whose bond carries two couplings: the
direct one through the first-star coefficient c_k = R e^{i theta_k} (strength t ~ R) and a
second-order one through the 2 kappa shell (|K + G| = 2 kp/sqrt3, close to k_c), which uses
c_{-i} c_{-j} = e^{i theta_k} e^{-i Theta} R^2 (strength s ~ R^2). With the bond
tau = t + s e^{-i Theta} (common phase e^{i theta_k}), the levels are
d - 2|tau| cos((Theta + 3 arg tau + 2 pi n)/3): at Theta = 0 the singlet-doublet splitting is
3 (t + s); for small Theta the Dirac gap is 2 sqrt3 (t - 2 s) sin(Theta/3), not
2 sqrt3 (t + s) sin(Theta/3).

At each EPS: t + s from the unforced splitting, t - 2 s from the gap of a weakly forced C3v
state (Theta ~ 0.01), hence t and s, against the O(R) coupling t_K_prediction and against t, s
extracted the same way from the O(R) Bloch matrix (bloch_matrix_hex) at the same R.
"""

import subprocess
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from kpoint_gap import triplet, first_star_B  # noqa: E402

from rosensweig_ld import bloch_matrix_hex, t_K_prediction, beta, L  # noqa: E402
from rosensweig_ld.model import KC, RHO  # noqa: E402
from rosensweig_ld.lattice import HexCell  # noqa: E402
from rosensweig_ld.dn import DNModel  # noqa: E402
from rosensweig_ld.static import HexSolver, Forced, theta  # noqa: E402
from rosensweig_ld.bloch import gamma_pattern_modes  # noqa: E402


def commit():
    try:
        return subprocess.check_output(["git", "rev-parse", "--short", "HEAD"],
                                       cwd=Path(__file__).resolve().parent, text=True).strip()
    except Exception:
        return "unknown"


def ts_from(t0, slope):
    """t, s from t + s = t0 and t - 2 s = slope."""
    return (2 * t0 + slope) / 3, (t0 - slope) / 3


def or_model(R, eps, mu, Th=0.01):
    K = KC / np.sqrt(3) * np.array([np.cos(np.pi / 6), np.sin(np.pi / 6)])
    kap = KC / np.sqrt(3)
    d = kap * L(kap, eps) / RHO

    def trip(T):
        w2 = np.linalg.eigvals(bloch_matrix_hex(K, R, eps, beta(mu), theta=(T, 0.0, 0.0))).real
        return np.sort(sorted(w2, key=lambda v: abs(v - d))[:3])

    tr = trip(0.0)
    t0 = ((tr[1] + tr[2]) / 2 - tr[0]) / 3
    tf = trip(Th)
    return ts_from(t0, (tf[2] - tf[1]) / (2 * np.sqrt(3) * np.sin(Th / 3)))


def main(mu, epss, nmax):
    rows = []
    for eps in epss:
        m = DNModel(eps, mu)
        cell = HexCell(nmax=nmax)
        st = HexSolver(cell, m).solve(R0=m.hex_lower_branch_guess())
        if not st.converged:
            print(f"eps {eps}: no lower-branch state")
            continue
        tr = triplet(st)
        t0 = ((tr[1] + tr[2]) / 2 - tr[0]) / 3
        wB2 = {list(i)[0]: w for w, i in gamma_pattern_modes(st)}["B1"][0]
        h = 0.003 * st.R * abs(wB2)
        sf = HexSolver(cell, Forced(m, h * first_star_B(cell)), sector="C3v")
        stf = sf.solve(a0=sf.project(st.c), tol=1e-12)
        assert stf.converged
        Th = theta(stf)
        trf = triplet(stf)
        slope = (trf[2] - trf[1]) / (2 * np.sqrt(3) * np.sin(Th / 3))
        t, s = ts_from(t0, slope)
        tR = t_K_prediction(st.R, eps, beta(mu))
        tO, sO = or_model(st.R, eps, mu)
        rows.append([eps, st.R, Th, t0, slope, t, s, tR, tO, sO])
        print(f"mu {mu} eps {eps:+.4f} R {st.R:.5f}: gap slope / (t+s) {slope / t0:.4f} | t/R {t / st.R:.4f} "
              f"(O(R) {tR / st.R:.4f}) s/R^2 {s / st.R**2:.3f} (O(R) Bloch matrix: t/R {tO / st.R:.4f}, "
              f"s/R^2 {sO / st.R**2:.3f})", flush=True)
    out = Path(__file__).resolve().parents[1] / "data" / f"kpoint_ring_mu{mu:g}.npz"
    np.savez(out, table=np.array(rows),
             columns=np.array(["eps", "R", "Theta", "t_plus_s", "t_minus_2s", "t", "s", "t_OR_theory",
                               "t_OR_matrix", "s_OR_matrix"]),
             mu=mu, nmax=nmax, commit=commit(),
             note="lower-branch DN hexagons; t + s from the Theta = 0 splitting/3, t - 2s from the "
                  "small-Theta gap / (2 sqrt3 sin(Theta/3)); same extraction on bloch_matrix_hex")
    print("wrote", out)


if __name__ == "__main__":
    a = sys.argv[1:]
    opt = lambda k, d: (a[a.index(k) + 1] if k in a else d)
    main(float(a[0]), [float(e) for e in a[1].split(",")], int(opt("--nmax", 4)))
