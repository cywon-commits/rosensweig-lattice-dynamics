"""Phonon / surface-wave bands of the nonlinear hexagonal Rosensweig crystal.

For each chi: D6 equilibrium at the stress-free lattice wavenumber k* (data/hex_elastic.json),
M = M_c; then along Gamma-M-K-Gamma the Bloch Hessian K_q and hydrodynamic DtN G_q
(rosensweig_ld.hexbloch, exact linearization of the hexcell discretization), and
omega^2 = eig(G_q K_q). Writes data/hex_bands_chi<chi>_N<N>.json; (earlier runs also cached
K and G at Gamma, M, K for scripts/hex_bands_analysis.py).

Usage: python scripts/hex_bands.py CHI N NZ AMP [CHI N NZ AMP ...] [goldstone]\n(symmetry sectors; with 'goldstone' the acoustic-sum-rule correction is applied and raw spectra are kept)
"""
import json
import os
import pathlib
import sys
import time

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from rosensweig_ld.hexcell import HexCell                     # noqa: E402
from rosensweig_ld.hexbloch import BlochProblem, full_cell, omega2, sectors, GoldstoneCorrection   # noqa: E402

A0 = 4*np.pi/np.sqrt(3)*np.array([[1.0, 0.5], [0.0, np.sqrt(3)/2]])
CACHE = pathlib.Path(os.environ.get("CS_WORKDIR", "/tmp")) / ".cache" / "hex_bands"
NKEEP = 24


def path_points(b1, b2):
    M = b1/2
    for K in ((b1 + b2)/3, (2*b1 + b2)/3, (2*b1 - b2)/3, (b1 - b2)/3, (b1 + 2*b2)/3):
        if abs(np.linalg.norm(K) - np.linalg.norm(b1)/np.sqrt(3)) < 1e-9 and \
                abs(np.linalg.norm(K - M) - np.linalg.norm(b1)/(2*np.sqrt(3))) < 1e-9:
            break
    G = np.zeros(2)
    pts, labels = [], []
    for f in (0, 0.04, 0.2, 0.4, 0.6, 0.8, 1.0):
        pts.append(G + f*(M - G)); labels.append('G' if f == 0 else ('M' if f == 1 else ''))
    for f in (1/3, 2/3, 1.0):
        pts.append(M + f*(K - M)); labels.append('K' if f == 1 else '')
    for f in (0.2, 0.4, 0.6, 0.8, 0.96):
        pts.append(K + f*(G - K)); labels.append('')
    s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(pts, axis=0), axis=1))]
    return np.array(pts), s, labels, M, K


def run(chi, N, Nz, amp, correct=False):
    el = json.loads((ROOT / "data" / "hex_elastic.json").read_text())[str(float(chi))]
    kstar = el["kstar"]
    A = A0/kstar
    red = HexCell(chi, N=N, Nz=Nz, A=A, ops='D6')
    b1, b2 = red.Bv[:, 0], red.Bv[:, 1]
    star = [b1, b2, b1 + b2] if abs(np.linalg.norm(b1 + b2) - np.linalg.norm(b1)) < 1e-9 else [b1, b2, b1 - b2]
    h, it, ok = red.anderson(amp*red.star(star), tol=1e-11)
    assert ok, "equilibrium not converged"
    cf = full_cell(chi, N, Nz, A)
    hf = h[red.orb]
    res0 = float(np.abs(red.T(h) - h).max())          # D6-reduced (the full-grid map needs a 2*N^2*Nz dense solve)
    bp = BlochProblem(cf, hf)
    gc = GoldstoneCorrection(bp, 'defl') if correct else None
    # first-shell Fourier amplitude R (h ~ sum_j 2R cos(G_j.x) + ...)
    R1 = float(cf.w @ (hf*np.cos(cf.xy @ b1)))
    pts, s, labels, M, K = path_points(b1, b2)
    CACHE.mkdir(parents=True, exist_ok=True)
    out = dict(chi=chi, N=N, Nz=Nz, kstar=kstar, tip=float(hf.max()), h2=float(cf.w @ hf**2), R1=R1,
               residual=res0, b1=b1.tolist(), b2=b2.tolist(), M=M.tolist(), K=K.tolist(),
               q=pts.tolist(), s=s.tolist(), labels=labels, omega2=[], omega2_raw=[], asymK=[], asymG=[],
               goldstone=(gc.defect.tolist() if gc else None))
    tag = f"chi{chi:g}_N{N}" + ("_gc" if correct else "")
    for i, q in enumerate(pts):
        t = time.time()
        lam_all, raw_all, aK, aG = [], [], [], []
        for S in sectors(cf, q):                       # symmetry sectors: same spectrum, smaller solves
            K = bp.hessian(q, S); G = bp.dtn(q, S)
            raw_all.extend(omega2(K, G, S.size)[0])
            if gc is not None:
                lam_all.extend(omega2(K + gc.matrix(q, S), G, S.size)[0])
            d = np.sqrt(S.size)
            Kw = d[:, None]*K/d[None, :]; Gw = d[:, None]*G/d[None, :]
            aK.append(np.abs(Kw - Kw.conj().T).max()/np.abs(Kw).max()); aG.append(np.abs(Gw - Gw.conj().T).max()/np.abs(Gw).max())
        raw = np.sort(raw_all); lam = np.sort(lam_all) if gc is not None else raw
        out["omega2"].append(lam[:NKEEP].tolist()); out["omega2_raw"].append(raw[:NKEEP].tolist())
        out["asymK"].append(float(max(aK))); out["asymG"].append(float(max(aG)))
        print(f"{tag} q{i:02d} {labels[i]:1s} |q|={np.linalg.norm(q):.3f} w2[:6]={np.round(lam[:6], 5)} raw={np.round(raw[:3], 5)} "
              f"{time.time()-t:.0f}s", flush=True)
        (ROOT / "data" / f"hex_bands_{tag}.json").write_text(json.dumps(out))
    return out


if __name__ == "__main__":
    a = sys.argv[1:]
    corr = 'goldstone' in a
    a = [x for x in a if x != 'goldstone']
    for j in range(0, len(a), 4):
        run(float(a[j]), int(a[j+1]), int(a[j+2]), float(a[j+3]), corr)
