"""Gamma-point resolution study with symmetry sectors: omega^2 per C2v sector vs N.

The translation pair (E1) sits in the two sectors odd under C2; its distance from zero measures the
discretization (aliasing) error of the Hessian. Optical levels: A1, E2, B1.
Usage: python scripts/hex_gamma_convergence.py CHI AMP NZ N1 N2 ...  -> data/hex_gamma_conv_chi<chi>.json
"""
import json
import pathlib
import sys
import time

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from rosensweig_ld.hexcell import HexCell                                        # noqa: E402
from rosensweig_ld.hexbloch import BlochProblem, full_cell, omega2, sectors       # noqa: E402

A0 = 4*np.pi/np.sqrt(3)*np.array([[1.0, 0.5], [0.0, np.sqrt(3)/2]])


def main(chi, amp, Nz, Ns):
    kst = json.loads((ROOT / "data" / "hex_elastic.json").read_text())[str(float(chi))]["kstar"]
    A = A0/kst
    res = []
    for N in Ns:
        t = time.time()
        red = HexCell(chi, N=N, Nz=Nz, A=A, ops='D6'); b1, b2 = red.Bv[:, 0], red.Bv[:, 1]
        h, it, ok = red.anderson(amp*red.star([b1, b2, b1 + b2]), tol=1e-11)
        cf = full_cell(chi, N, Nz, A); hf = h[red.orb]
        bp = BlochProblem(cf, hf)
        q = np.zeros(2)
        rec = dict(N=N, Nz=Nz, tip=float(hf.max()), sectors=[])
        allw = []
        for S in sectors(cf, q):
            K, G = bp.hessian(q, S), bp.dtn(q, S)
            w2 = np.sort(omega2(K, G, S.size)[0])[:6]
            rec['sectors'].append(w2.tolist()); allw.extend(w2)
        rec['E1'] = [rec['sectors'][i][0] for i in (2, 3)]   # sectors with chi(C2) = -1
        rec['low'] = np.sort(allw)[:8].tolist()
        rec['time'] = time.time() - t
        res.append(rec)
        print(f"N={N} tip={rec['tip']:.4f} E1={np.round(rec['E1'], 5)} low={np.round(rec['low'], 4)} {rec['time']:.0f}s", flush=True)
        (ROOT / "data" / f"hex_gamma_conv_chi{chi:g}.json").write_text(json.dumps(res))
    return res


if __name__ == "__main__":
    a = sys.argv[1:]
    main(float(a[0]), float(a[1]), int(a[2]), [int(x) for x in a[3:]])
