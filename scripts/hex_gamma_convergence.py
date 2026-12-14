"""Gamma-point resolution study (static Hessian, Goldstone residual |K dxh|/|dxh|, omega^2) for one chi.
Usage: python scripts/hex_gamma_convergence.py CHI AMP N,NZ [N,NZ ...]   e.g.  2.0 0.8 18,12 24,12 24,16
"""
import sys, json, time, numpy as np
import pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'src'))
from rosensweig_ld.hexcell import HexCell
from rosensweig_ld.hexbloch import BlochProblem, full_cell, omega2
A0 = 4*np.pi/np.sqrt(3)*np.array([[1.0, 0.5], [0.0, np.sqrt(3)/2]])
chi, amp = float(sys.argv[1]), float(sys.argv[2])
kst = json.load(open(pathlib.Path(__file__).resolve().parents[1] / 'data' / 'hex_elastic.json'))[str(chi)]['kstar']
for spec in sys.argv[3:]:
    N, Nz = map(int, spec.split(','))
    t = time.time()
    A = A0/kst
    red = HexCell(chi, N=N, Nz=Nz, A=A, ops='D6'); b1, b2 = red.Bv[:, 0], red.Bv[:, 1]
    h, it, ok = red.anderson(amp*red.star([b1, b2, b1 + b2]), tol=1e-11)
    f = red.energy(h)
    cf = full_cell(chi, N, Nz, A); hf = h[red.orb]
    bp = BlochProblem(cf, hf)
    K = bp.hessian([0.0, 0.0])
    gx = cf.H['x'] @ hf
    rq = (gx @ K @ gx)/(gx @ gx)
    no = K.shape[0]
    Q = np.linalg.qr(np.eye(no) - 1.0/no)[0][:, :no-1]
    lam = np.linalg.eigvalsh(Q.T @ (0.5*(K + K.T)) @ Q)
    G = bp.dtn([0.0, 0.0])
    w2 = np.sort(omega2(K, G)[0])
    print(f"N={N} Nz={Nz} ok={ok} tip={h.max():.4f} f={f:.6f} |Kgx|/|gx|={np.linalg.norm(K@gx)/np.linalg.norm(gx):.2e} "
          f"RQ={rq:.2e} static_low={np.round(lam[:6],4)} w2_low={np.round(w2[:7],4)} {time.time()-t:.0f}s", flush=True)
    del K, G, bp, cf
