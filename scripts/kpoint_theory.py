"""K-point two-triplet theory: exact effective couplings and their O(R), O(R^2) content.

At K the six pattern bands come from two plane-wave triplets, a_i (|k| = 1/sqrt3) and b_i = -2 a_i
(|k| = 2/sqrt3). With stiffness K (energy Hessian) and inertia M = G^-1, the Bloch problem
K u = omega^2 M u is reduced exactly to the 6-state space by a Schur complement,
    Phi_eff(E) = (K - E M)_PP - (K - E M)_PQ (K - E M)_QQ^-1 (K - E M)_QP,
linearized as K_eff - E M_eff at E0. C3v makes K_eff, M_eff circulant in each triplet:
    on-site k_a, k_b;  intra-triplet s_a (a_i a_{i+1}), s_b;  inter c (a_i b_j, i != j), c' (a_i b_i).
Levels: A1 block [[k_a + 2 s_a, c' + 2c], [., k_b + 2 s_b]], E block [[k_a - s_a, c' - c], [., k_b - s_b]].

Order by order: operators for the prescribed patterns s*zeta1 (first shell of the equilibrium) and
s*zeta_r (its higher shells) give the vertices K1, K2 and G1, G2 by central differences; the O(R)
and O(R^2) truncations are compared with the exact nonlinear operators.
Usage: python scripts/kpoint_theory.py CHI N NZ AMP  -> data/kpoint_theory_chi<chi>.json
"""
import json
import pathlib
import sys
import time

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from rosensweig_ld.hexcell import HexCell                      # noqa: E402
from rosensweig_ld.hexbloch import BlochProblem, full_cell, full_operators, GoldstoneCorrection  # noqa: E402
from hex_bands import path_points                              # noqa: E402

A0 = 4*np.pi/np.sqrt(3)*np.array([[1.0, 0.5], [0.0, np.sqrt(3)/2]])


def herm(X):
    return 0.5*(X + X.conj().T)


def plane_waves(cell, q):
    """Unitary map from plane-wave coefficients to grid envelopes, and the wavevectors G+q."""
    N = cell.N
    m = np.fft.fftfreq(N)*N
    best = []
    for m1 in m:
        for m2 in m:
            c = [(m1 + k1*N, m2 + k2*N) for k1 in (-1, 0, 1) for k2 in (-1, 0, 1)]
            vs = [cell.Bv @ np.array(x) + q for x in c]
            best.append(min(vs, key=np.linalg.norm))
    kv = np.array(best)
    Gv = kv - q
    F = np.exp(1j*cell.xy @ Gv.T)/N
    return F, kv


def triplets(kv, b):
    """Indices of a1,a2,a3 (|k| = b/sqrt3, a_{i+1} = C3 a_i) and b_i = -2 a_i."""
    r = np.linalg.norm(kv, axis=1)
    ia = np.where(np.abs(r - b/np.sqrt(3)) < 1e-6*b)[0]
    assert len(ia) == 3, ia
    R = np.array([[-0.5, -np.sqrt(3)/2], [np.sqrt(3)/2, -0.5]])
    a1 = ia[0]
    find = lambda v: int(np.argmin(np.linalg.norm(kv - v, axis=1)))
    A = [a1, find(R @ kv[a1]), find(R @ R @ kv[a1])]
    B = [find(-2*kv[i]) for i in A]
    for i in A + B:
        pass
    assert np.allclose(np.linalg.norm(kv[B], axis=1), 2*b/np.sqrt(3))
    return A, B


def reduce6(K, M, P, E0, dE=1e-4):
    n = K.shape[0]
    Q = np.setdiff1d(np.arange(n), P)
    def phi(E):
        X = K - E*M
        return X[np.ix_(P, P)] - X[np.ix_(P, Q)] @ np.linalg.solve(X[np.ix_(Q, Q)], X[np.ix_(Q, P)])
    p0, pp, pm = phi(E0), phi(E0 + dE), phi(E0 - dE)
    Meff = -(pp - pm)/(2*dE)
    Keff = p0 + E0*Meff
    return herm(Keff), herm(Meff)


def params(X):
    """Circulant parameters of a 6x6 C3v-symmetric matrix in the basis (a1,a2,a3,b1,b2,b3)."""
    a, b = range(3), range(3, 6)
    ka = np.mean([X[i, i] for i in a]).real; kb = np.mean([X[i, i] for i in b]).real
    sa = np.mean([X[i, (i+1) % 3] for i in a]); sb = np.mean([X[3+i, 3+(i+1) % 3] for i in a])
    c = np.mean([X[i, 3+j] for i in a for j in a if i != j]); cp = np.mean([X[i, 3+i] for i in a])
    spread = max(np.std([X[i, (i+1) % 3] for i in a]), np.std([X[i, 3+j] for i in a for j in a if i != j]))
    return dict(k_a=ka, k_b=kb, s_a=complex(sa), s_b=complex(sb), c=complex(c), c_p=complex(cp), spread=float(spread))


def levels6(Keff, Meff):
    w = np.linalg.eigvals(np.linalg.solve(Meff, Keff))
    return np.sort(w.real)


def sector_levels(p_K, p_M):
    out = {}
    for name, sgn in (('A1', 2), ('E', -1)):
        Kb = np.array([[p_K['k_a'] + sgn*p_K['s_a'].real, p_K['c_p'].real + sgn*p_K['c'].real],
                       [0, p_K['k_b'] + sgn*p_K['s_b'].real]]); Kb[1, 0] = Kb[0, 1]
        Mb = np.array([[p_M['k_a'] + sgn*p_M['s_a'].real, p_M['c_p'].real + sgn*p_M['c'].real],
                       [0, p_M['k_b'] + sgn*p_M['s_b'].real]]); Mb[1, 0] = Mb[0, 1]
        out[name] = np.sort(np.linalg.eigvals(np.linalg.solve(Mb, Kb)).real).tolist()
    return out


def main(chi, N, Nz, amp):
    t0 = time.time()
    kst = json.loads((ROOT / "data" / "hex_elastic.json").read_text())[str(float(chi))]["kstar"]
    A = A0/kst
    red = HexCell(chi, N=N, Nz=Nz, A=A, ops='D6')
    bb1, bb2 = red.Bv[:, 0], red.Bv[:, 1]
    h, it, ok = red.anderson(amp*red.star([bb1, bb2, bb1 + bb2]), tol=1e-11)
    cf = full_cell(chi, N, Nz, A)
    hf = h[red.orb]
    bnorm = np.linalg.norm(bb1)
    # split the equilibrium into first shell and the rest
    F0, k0 = plane_waves(cf, np.zeros(2))
    c0 = F0.conj().T @ hf
    sh1 = np.abs(np.linalg.norm(k0, axis=1) - bnorm) < 1e-6
    z1 = np.real(F0[:, sh1] @ c0[sh1]); zr = hf - z1
    R1 = float(np.abs(c0[sh1]).mean()/N)            # zeta1 = sum_j 2 R1 cos(G_j.x)
    _, _, _, Mpt, Kpt = path_points(bb1, bb2)
    q = Kpt
    F, kv = plane_waves(cf, q)
    P = list(sum(triplets(kv, bnorm), []))
    ops = {}
    def KG(hh, correct=False):
        bp = BlochProblem(cf, hh)
        gc = GoldstoneCorrection(bp, 'defl') if correct else None
        Kf, Gf = full_operators(bp, q, gc)
        K = F.conj().T @ herm(Kf) @ F
        G = F.conj().T @ herm(Gf) @ F
        return herm(K), herm(G)
    s = 0.05
    ops['0'] = KG(0*hf)
    ops['+1'], ops['-1'] = KG(s*z1), KG(-s*z1)
    ops['+r'], ops['-r'] = KG(s*zr), KG(-s*zr)
    ops['h'] = KG(hf, correct=CORRECT)
    K0, G0 = ops['0']
    K1 = (ops['+1'][0] - ops['-1'][0])/(2*s); G1 = (ops['+1'][1] - ops['-1'][1])/(2*s)
    K2 = (ops['+1'][0] - 2*K0 + ops['-1'][0])/(2*s**2); G2 = (ops['+1'][1] - 2*G0 + ops['-1'][1])/(2*s**2)
    K1r = (ops['+r'][0] - ops['-r'][0])/(2*s); G1r = (ops['+r'][1] - ops['-r'][1])/(2*s)
    variants = {
        'exact': ops['h'],
        'O(R)': (K0 + K1, G0 + G1),
        'O(R^2)': (K0 + K1 + K2 + K1r, G0 + G1 + G2 + G1r),
    }
    out = dict(chi=chi, N=N, Nz=Nz, kstar=kst, R1=R1, tip=float(hf.max()), q=q.tolist(),
               k_a=float(np.linalg.norm(kv[P[0]])), k_b=float(np.linalg.norm(kv[P[3]])))
    # first-order matrix elements (per unit R1) for comparison with closed forms
    a1, a2, a3, b1, b2, b3 = P
    out['vertex_per_R'] = {
        'K1_a1a2': complex(K1[a1, a2]/R1), 'K1_a1b2': complex(K1[a1, b2]/R1), 'K1_a1b1': complex(K1[a1, b1]/R1),
        'G1_a1a2': complex(G1[a1, a2]/R1), 'G1_a1b2': complex(G1[a1, b2]/R1),
        'K0_aa': complex(K0[a1, a1]), 'K0_bb': complex(K0[b1, b1]), 'G0_aa': complex(G0[a1, a1]), 'G0_bb': complex(G0[b1, b1]),
        'K2_aa_per_R2': complex(K2[a1, a1]/R1**2), 'K2_bb_per_R2': complex(K2[b1, b1]/R1**2),
        'K2_b1b2_per_R2': complex(K2[b1, b2]/R1**2), 'K2_a1b1_per_R2': complex(K2[a1, b1]/R1**2)}
    for name, (K, G) in variants.items():
        M = np.linalg.inv(G)
        full = np.sort(np.linalg.eigvals(np.linalg.solve(M, K)).real)
        low = full[full > -1][:8] if name == 'exact' else full[:8]
        rec = dict(levels_full=np.sort(np.linalg.eigvals(G @ K).real)[:8].tolist())
        for tag, E0 in (('lowpair', np.mean(np.sort(np.linalg.eigvals(G @ K).real)[:3])),
                        ('uppair', np.mean(np.sort(np.linalg.eigvals(G @ K).real)[3:6]))):
            Ke, Me = reduce6(K, M, P, E0)
            pK, pM = params(Ke), params(Me)
            rec[tag] = dict(E0=float(E0), K=pK, M=pM, levels6=levels6(Ke, Me).tolist(), sectors=sector_levels(pK, pM))
            # without Loewdin elimination (bare 6x6 block)
        Kb, Mb = herm(K[np.ix_(P, P)]), herm(M[np.ix_(P, P)])
        rec['bare'] = dict(K=params(Kb), M=params(Mb), levels6=levels6(Kb, Mb).tolist())
        out[name] = rec
        print(name, np.round(rec['levels_full'][:6], 5), flush=True)
    def ser(o):
        if isinstance(o, complex):
            return [o.real, o.imag]
        if isinstance(o, (np.floating, np.integer)):
            return o.item()
        if isinstance(o, np.ndarray):
            return o.tolist()
        raise TypeError(type(o))
    (ROOT / "data" / f"kpoint_theory_chi{chi:g}{'_N' + str(N) if N != 18 else ''}.json").write_text(json.dumps(out, default=ser, indent=1))
    print('time', time.time() - t0)
    return out


CORRECT = False
if __name__ == "__main__":
    CORRECT = len(sys.argv) > 5 and sys.argv[5] == 'goldstone'
    main(float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]))
