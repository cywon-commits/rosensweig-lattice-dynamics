"""Validate the Goldstone (acoustic-sum-rule) correction: raw vs corrected spectra at Gamma, small q, M, K.

Usage: python scripts/hex_goldstone_check.py CHI AMP NZ N1 N2 ... -> data/hex_goldstone_check_chi<chi>.json
"""
import json
import pathlib
import sys
import time

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(ROOT / "scripts"))
from rosensweig_ld.hexcell import HexCell                                                    # noqa: E402
from rosensweig_ld.hexbloch import BlochProblem, full_cell, spectrum, spectrum_corrected, GoldstoneCorrection  # noqa: E402
from hex_bands import path_points                                                            # noqa: E402

A0 = 4*np.pi/np.sqrt(3)*np.array([[1.0, 0.5], [0.0, np.sqrt(3)/2]])


def main(chi, amp, Nz, Ns, mode='proj'):
    kst = json.loads((ROOT / "data" / "hex_elastic.json").read_text())[str(float(chi))]["kstar"]
    A = A0/kst
    res = []
    for N in Ns:
        t0 = time.time()
        red = HexCell(chi, N=N, Nz=Nz, A=A, ops='D6'); b1, b2 = red.Bv[:, 0], red.Bv[:, 1]
        h, it, ok = red.anderson(amp*red.star([b1, b2, b1 + b2]), tol=1e-11)
        cf = full_cell(chi, N, Nz, A); hf = h[red.orb]
        bp = BlochProblem(cf, hf)
        gc = GoldstoneCorrection(bp, mode)
        pts, s, lab, M, K = path_points(b1, b2)
        rec = dict(N=N, Nz=Nz, mode=mode, defect=gc.defect.tolist(), loc=gc.loc, points={})
        for i in (0, 1, 2, 6, 9, len(pts) - 1, len(pts) - 2):
            q = pts[i]
            raw = spectrum(bp, q, 8)[0]
            cor = spectrum_corrected(bp, q, gc, 8)
            rec['points'][i] = dict(q=float(np.linalg.norm(q)), label=lab[i], raw=raw.tolist(), cor=cor.tolist())
        for name, (i1, i2) in (('GM', (1, 2)), ('GK', (len(pts) - 1, len(pts) - 2))):
            q1, q2 = rec['points'][i1]['q'], rec['points'][i2]['q']
            for kind in ('raw', 'cor'):
                w1, w2 = np.array(rec['points'][i1][kind][:2]), np.array(rec['points'][i2][kind][:2])
                c2 = (w2 - w1)/(q2**2 - q1**2)
                rec[f'c_{name}_{kind}'] = [float(np.sqrt(x)) if x > 0 else None for x in c2]
                rec[f'c_{name}_{kind}_single'] = [float(np.sqrt(x)/q1) if x > 0 else None for x in w1]
        rec['time'] = time.time() - t0
        res.append(rec)
        print(f"N={N} defect={np.round(gc.defect, 5)} cGM raw={rec['c_GM_raw']} cor={rec['c_GM_cor']} single-q cor={rec['c_GM_cor_single']} "
              f"Gamma cor={np.round(rec['points'][0]['cor'][:6], 4)} M cor={np.round(rec['points'][6]['cor'][:4], 4)} "
              f"K raw={np.round(rec['points'][9]['raw'][:6], 4)} K cor={np.round(rec['points'][9]['cor'][:6], 4)} {rec['time']:.0f}s", flush=True)
        (ROOT / "data" / f"hex_goldstone_check_chi{chi:g}_{mode}.json").write_text(json.dumps(res))


if __name__ == "__main__":
    a = sys.argv[1:]
    mode = a[3] if a[3] in ('proj', 'defl') else 'proj'
    Ns = [int(x) for x in a[3:] if x not in ('proj', 'defl')]
    main(float(a[0]), float(a[1]), int(a[2]), Ns, mode)
