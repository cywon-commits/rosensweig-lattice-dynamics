"""Second-order coupling of the K-point Dirac triplet in the O(R) problem (paper II, Sec. III).

    python scripts/kpoint_second_order.py  -> data/kpoint_second_order.json

In the first-order plane-wave problem (bloch_matrix_hex, M = G U / rho with G = G0 + G1,
U = L + W) the three waves a_i, |a_i| = kappa = kc/sqrt3, are coupled directly by the
first-star harmonics (bond -t e^{i theta_k}, t ~ R) and, at second order in R, by two paths
with the winding -2 (phase e^{i theta_k} e^{-i Theta}):

  s_b   through the triplet b_k = -2 a_k of length 2 kappa (near the critical circle):
        bond -sum_b M_{a_i b} M_{b a_j} / (lambda_a - lambda_b) at order R^2;
  s_dir the direct R^2 term of the product G1 W in M = G U.

The ring bond is tau = t + s e^{-i Theta}, s = s_b + s_dir (< 0), and the levels are
lambda_a - 2|tau| cos((Theta + 3 arg tau + 2 pi n)/3). For small s:
  Delta_up  = 2 sqrt3 (t - 2 s) sin(Theta/3),  Delta_low = 2 sqrt3 (t + 2 s) sin((pi - Theta)/3),
  singlet-doublet splitting at Theta = 0: 3 (t + s).
Output: t/R, s_b/R^2, s_dir/R^2, s/R^2 (also from the levels of the full matrix), 2|s|/(t beta)
for a beta scan at eps = 0, and the two gaps of the full matrix against the ring and against
the first-order law at k_c R = 0.005, 0.01.
"""

import json
import subprocess
from pathlib import Path

import numpy as np

from rosensweig_ld import bloch_matrix_hex, t_K_prediction, beta
from rosensweig_ld.model import KC, L

NSH = 4
K = KC / np.sqrt(3) * np.array([np.cos(np.pi / 6), np.sin(np.pi / 6)])
KAP = KC / np.sqrt(3)


def commit():
    try:
        return subprocess.check_output(["git", "rev-parse", "--short", "HEAD"],
                                       cwd=Path(__file__).resolve().parent, text=True).strip()
    except Exception:
        return "unknown"


def basis():
    b1 = KC * np.array([1.0, 0.0])
    b2 = KC * np.array([-0.5, np.sqrt(3) / 2])
    Gs = np.array([m * b1 + n * b2 for m in range(-NSH, NSH + 1) for n in range(-NSH, NSH + 1)])
    kn = np.linalg.norm(Gs + K, axis=1)
    A = np.where(abs(kn - KAP) < 1e-9)[0]
    B = np.where(abs(kn - 2 * KAP) < 1e-9)[0]
    return len(Gs), A, B


def M(R, b, Th=0.0, eps=0.0):
    return bloch_matrix_hex(K, R, eps, b, theta=(Th, 0.0, 0.0), nsh=NSH)


def triplet(R, b, Th, eps=0.0):
    lam0 = KAP * L(KAP, eps)
    w = np.linalg.eigvals(M(R, b, Th, eps)).real
    return np.sort(sorted(w, key=lambda v: abs(v - lam0))[:3])


def ts_levels(R, b, eps=0.0, dTh=0.01):
    """t, s from the levels: splitting 3(t + s) at Theta = 0, small-Theta gap 2 sqrt3 (t - 2s) sin(Theta/3)."""
    tr = triplet(R, b, 0.0, eps)
    t0 = ((tr[1] + tr[2]) / 2 - tr[0]) / 3
    tf = triplet(R, b, dTh, eps)
    sl = (tf[2] - tf[1]) / (2 * np.sqrt(3) * np.sin(dTh / 3))
    return (2 * t0 + sl) / 3, (t0 - sl) / 3


def perturbative(b, eps=0.0, R=1e-3):
    n, A, B = basis()
    lam_a = KAP * L(KAP, eps)
    M1 = M(R, b, 0.0, eps) / R
    D = np.diag(M(0.0, b, 0.0, eps)).real
    t = -M1[A[0], A[1]].real
    others = [q for q in range(n) if q not in A]

    def bond2(Q):
        return sum(M1[A[0], q] * M1[q, A[1]] / (lam_a - D[q]) for q in Q).real

    s_b = -bond2(B)
    s_all2 = -bond2(others)
    e1 = M(1e-3, b, 0.0, eps)[A[0], A[1]].real
    e2 = M(2e-3, b, 0.0, eps)[A[0], A[1]].real
    s_dir = -(e2 / 2e-3 - e1 / 1e-3) / 1e-3
    return t, s_b, s_all2, s_dir, lam_a - 2 * KAP * L(2 * KAP, eps)


def ring_gaps(t, s, Th):
    tau = t + s * np.exp(-1j * Th)
    Phi = Th + 3 * np.angle(tau)
    lv = np.sort([-2 * abs(tau) * np.cos((Phi + 2 * np.pi * n) / 3) for n in range(3)])
    return lv[2] - lv[1], lv[1] - lv[0]


def main():
    out = {"commit": commit(), "eps": 0.0, "nsh": NSH, "by_mu": {}, "beta_scan": [], "gaps": []}
    for mu in (1.5, 2.0, 3.0, 10.0):
        b = beta(mu)
        t, s_b, s_all2, s_dir, dlam = perturbative(b)
        tl, sl = ts_levels(2e-3, b)
        rec = dict(beta=b, t_over_R=t, t_formula=t_K_prediction(1.0, 0.0, b), s_b=s_b,
                   s_second_order_all=s_all2, s_dir=s_dir, s_total=s_all2 + s_dir,
                   t_levels=tl / 2e-3, s_levels=sl / 2e-3**2, lam_a_minus_lam_b=dlam,
                   rel_dev_up_per_R=2 * abs(s_all2 + s_dir) / t,
                   rel_dev_up_per_R_over_beta=2 * abs(s_all2 + s_dir) / t / b)
        out["by_mu"][f"{mu:g}"] = rec
        print(f"mu {mu}: t/R {t:.4f} (Eq. t {rec['t_formula']:.4f}); s/R^2 = s_b {s_b:.3f} "
              f"(+ other intermediates {s_all2 - s_b:.3f}) + s_dir {s_dir:.3f} = {rec['s_total']:.3f}; "
              f"from levels {rec['s_levels']:.3f}; 2|s|/t = {rec['rel_dev_up_per_R']:.1f} k_c R "
              f"= {rec['rel_dev_up_per_R_over_beta']:.1f} beta k_c R; lambda_a - lambda_b {dlam:.4f}")
        for R in (0.005, 0.01):
            for Th in (0.3, np.pi / 2, 2.5):
                tr = triplet(R, b, Th)
                gu, gl = tr[2] - tr[1], tr[1] - tr[0]
                ru, rl = ring_gaps(t * R, rec["s_total"] * R**2, Th)
                fu = 2 * np.sqrt(3) * t * R * np.sin(Th / 3)
                fl = 2 * np.sqrt(3) * t * R * np.sin((np.pi - Th) / 3)
                out["gaps"].append(dict(mu=mu, R=R, Theta=Th, up=gu, low=gl, up_ring=ru, low_ring=rl,
                                        up_first_order=fu, low_first_order=fl))
                print(f"   k_c R {R} Theta {Th:.2f}: Delta_up/ring {gu / ru:.4f} (/first-order law {gu / fu:.4f}) "
                      f"Delta_low/ring {gl / rl:.4f} (/law {gl / fl:.4f})")
    for b in (0.0, 0.1, 0.2, 1 / 3, 0.5, 0.818):
        tl, sl = ts_levels(1e-3, b)
        t, s = tl / 1e-3, sl / 1e-6
        out["beta_scan"].append(dict(beta=b, t_over_R=t, s_over_R2=s, rel_dev_per_R=2 * abs(s) / t))
        print(f"beta {b:.3f}: t/R {t:.4f} s/R^2 {s:.3f} 2|s|/t {2 * abs(s) / t:.2f}"
              + (f" = {2 * abs(s) / t / b:.1f} beta" if b else ""))
    p = Path(__file__).resolve().parents[1] / "data" / "kpoint_second_order.json"
    p.write_text(json.dumps(out, indent=1))
    print("wrote", p)


if __name__ == "__main__":
    main()
