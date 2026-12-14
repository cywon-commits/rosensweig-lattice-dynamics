"""Theta-Dirac mass of the K-point doublets in the two-triplet model (parameters from kpoint_theory.py).

Leading-order phases (gauge theta1 = theta2 = 0, theta3 = Theta): a-a bond a1-a3 ~ e^{-i Theta}, b-b bond b1-b3 ~ e^{2i Theta},
a-b bonds b1-a2 ~ e^{i Theta}, b3-a2 ~ e^{-i Theta}, same-index b1-a1 ~ e^{i Theta}, b3-a3 ~ e^{-i Theta}; others real.
First-order formula for each E doublet with sector eigenvector v = (alpha, beta):
    m/Theta = (2/sqrt3) |alpha^2 tau_a - 2 beta^2 tau_b + 2 alpha beta tau_ab| / (v^T M_E v),  tau = s^K - omega^2 s^M.
Checked here against direct diagonalization of the phased 6x6 pencil.
Usage: python scripts/kpoint_dirac.py CHI[:N] [CHI[:N] ...] -> data/kpoint_dirac.json
"""
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from rosensweig_ld.bloch_or import t_K_prediction   # noqa: E402


def g(p, k):
    v = p[k]
    return v[0] if isinstance(v, list) else v


def six(p, Th):
    """Phased 6x6 Hermitian matrix from circulant parameters p (basis a1,a2,a3,b1,b2,b3)."""
    ka, kb, sa, sb, c, cp = (g(p, k) for k in ('k_a', 'k_b', 's_a', 's_b', 'c', 'c_p'))
    X = np.zeros((6, 6), complex)
    X[[0, 1, 2], [0, 1, 2]] = ka; X[[3, 4, 5], [3, 4, 5]] = kb
    e = np.exp(1j*Th)
    X[1, 0] = sa; X[2, 1] = sa; X[0, 2] = sa/e                       # a: flux -Theta
    X[4, 3] = sb; X[5, 4] = sb; X[3, 5] = sb*e**2                    # b: flux +2 Theta
    X[3, 1] = c*e; X[3, 2] = c; X[4, 2] = c; X[4, 0] = c; X[5, 0] = c; X[5, 1] = c/e   # a-b, first shell
    X[3, 0] = cp*e; X[4, 1] = cp; X[5, 2] = cp/e                     # a_i-b_i, sqrt3 shell
    for i in range(6):
        for j in range(i):
            if X[i, j] != 0 and X[j, i] == 0:
                X[j, i] = np.conj(X[i, j])
            elif X[j, i] != 0 and X[i, j] == 0:
                X[i, j] = np.conj(X[j, i])
    return X


def sector_E(pK, pM):
    K = np.array([[g(pK, 'k_a') - g(pK, 's_a'), g(pK, 'c_p') - g(pK, 'c')], [0, g(pK, 'k_b') - g(pK, 's_b')]]); K[1, 0] = K[0, 1]
    M = np.array([[g(pM, 'k_a') - g(pM, 's_a'), g(pM, 'c_p') - g(pM, 'c')], [0, g(pM, 'k_b') - g(pM, 's_b')]]); M[1, 0] = M[0, 1]
    return K, M


def doublet(pK, pM, which):
    KE, ME = sector_E(pK, pM)
    w, V = np.linalg.eig(np.linalg.solve(ME, KE))
    o = np.argsort(w.real); w, V = w.real[o], V.real[:, o]
    i = 0 if which == 'lower' else 1
    v = V[:, i]; w2 = w[i]
    tau = {k: g(pK, k) - w2*g(pM, k) for k in ('s_a', 's_b', 'c')}
    a, b = v
    num = a*a*tau['s_a'] - 2*b*b*tau['s_b'] + 2*a*b*tau['c']
    mass = 2/np.sqrt(3)*abs(num)/(v @ ME @ v)
    # direct check: phased 6x6 at small Theta
    Th = 1e-3
    lev = np.sort(np.linalg.eigvals(np.linalg.solve(six(pM, Th), six(pK, Th))).real)
    pair = sorted(lev, key=lambda x: abs(x - w2))[:2]
    return dict(omega2=float(w2), v=[float(a), float(b)], tau_a=float(tau['s_a']), tau_b=float(tau['s_b']),
                tau_ab=float(tau['c']), mass_per_Theta=float(mass), mass_per_Theta_direct=float(abs(pair[1] - pair[0])/Th),
                weights={'a': float(a*a*tau['s_a']), 'b': float(-2*b*b*tau['s_b']), 'ab': float(2*a*b*tau['c'])})


def main(chis):
    out = {}
    for spec in chis:
        chi, N = (float(spec.split(':')[0]), spec.split(':')[1]) if ':' in spec else (float(spec), None)
        d = json.loads((ROOT / "data" / f"kpoint_theory_chi{chi:g}{'_N' + N if N else ''}.json").read_text())
        rec = {'R1': d['R1']}
        for var in ('O(R)', 'O(R^2)', 'exact'):
            r = {}
            for which, tag in (('lower', 'lowpair'), ('upper', 'uppair')):
                pK, pM = d[var][tag]['K'], d[var][tag]['M']
                r[which] = doublet(pK, pM, which)
                sec = d[var][tag]['sectors']
                r[which]['split_A1_minus_E'] = (sec['A1'][0] - sec['E'][0]) if which == 'lower' else (sec['A1'][1] - sec['E'][1])
            rec[var] = r
        tK = float(t_K_prediction(d['R1'], 0.0, chi/(2 + chi)))
        rec['single_triplet_OR'] = {'t_K': tK, 'mass_per_Theta': 2/np.sqrt(3)*tK, 'split_3t': 3*tK}
        out[spec] = rec
        for var in ('O(R)', 'O(R^2)', 'exact'):
            for which in ('lower', 'upper'):
                x = rec[var][which]
                print(f"chi={chi} {var:7s} {which}: w2={x['omega2']:.4f} m/Theta={x['mass_per_Theta']:.5f} (direct {x['mass_per_Theta_direct']:.5f}) "
                      f"split={x['split_A1_minus_E']:+.4f} weights={ {k: round(v, 5) for k, v in x['weights'].items()} }")
        print(f"chi={chi} single-triplet O(R): t_K={tK:.4f} m/Theta={2/np.sqrt(3)*tK:.5f} 3t={3*tK:.4f}")
    (ROOT / "data" / "kpoint_dirac.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main(sys.argv[1:])
