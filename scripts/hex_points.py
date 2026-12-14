"""omega^2 (raw and Goldstone-corrected) at selected path points, for resolution checks.

Usage: python scripts/hex_points.py CHI AMP NZ N IDX[,IDX...]   -> data/hex_points_chi<chi>_N<N>.json
IDX are indices into hex_bands.path_points (0 = Gamma, 6 = M, 9 = K).
"""
import json
import pathlib
import sys
import time

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(ROOT / "scripts"))
from rosensweig_ld.hexcell import HexCell                                                         # noqa: E402
from rosensweig_ld.hexbloch import BlochProblem, full_cell, spectrum, spectrum_corrected, GoldstoneCorrection  # noqa: E402
from hex_bands import path_points                                                                 # noqa: E402

A0 = 4*np.pi/np.sqrt(3)*np.array([[1.0, 0.5], [0.0, np.sqrt(3)/2]])

chi, amp, Nz, N = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
idx = [int(x) for x in sys.argv[5].split(',')]
kst = json.loads((ROOT / "data" / "hex_elastic.json").read_text())[str(chi)]["kstar"]
A = A0/kst
red = HexCell(chi, N=N, Nz=Nz, A=A, ops='D6'); b1, b2 = red.Bv[:, 0], red.Bv[:, 1]
h, it, ok = red.anderson(amp*red.star([b1, b2, b1 + b2]), tol=1e-11)
cf = full_cell(chi, N, Nz, A); hf = h[red.orb]
bp = BlochProblem(cf, hf)
gc = GoldstoneCorrection(bp, 'defl')
pts, s, lab, M, K = path_points(b1, b2)
out = dict(chi=chi, N=N, Nz=Nz, tip=float(hf.max()), defect=gc.defect.tolist(), points={})
for i in idx:
    t = time.time()
    raw = spectrum(bp, pts[i], 10)[0]; cor = spectrum_corrected(bp, pts[i], gc, 10)
    out['points'][i] = dict(label=lab[i], q=float(np.linalg.norm(pts[i])), raw=raw.tolist(), cor=cor.tolist())
    print(f"N={N} q{i} {lab[i]} raw={np.round(raw[:7], 4)} cor={np.round(cor[:7], 4)} {time.time()-t:.0f}s", flush=True)
    (ROOT / "data" / f"hex_points_chi{chi:g}_N{N}.json").write_text(json.dumps(out))
