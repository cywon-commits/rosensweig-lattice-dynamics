"""Phonon / surface-wave bands of the nonlinear hexagonal Rosensweig crystal.

For each chi: D6 equilibrium at the stress-free lattice wavenumber k* (data/hex_elastic.json),
M = M_c; then along Gamma-M-K-Gamma the Bloch Hessian K_q and hydrodynamic DtN G_q
(rosensweig_ld.hexbloch, exact linearization of the hexcell discretization), and
omega^2 = eig(G_q K_q). Writes data/hex_bands_chi<chi>_N<N>.json; K and G at Gamma, M, K
are kept in $CS_WORKDIR/.cache (or /tmp) for the symmetry analysis.

Usage: python scripts/hex_bands.py CHI N NZ AMP [CHI N NZ AMP ...]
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
from rosensweig_ld.hexbloch import BlochProblem, full_cell, omega2   # noqa: E402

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


def run(chi, N, Nz, amp):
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
    res0 = float(np.abs(cf.T(hf) - hf).max())
    bp = BlochProblem(cf, hf)
    # first-shell Fourier amplitude R (h ~ sum_j 2R cos(G_j.x) + ...)
    R1 = float(cf.w @ (hf*np.cos(cf.xy @ b1)))
    pts, s, labels, M, K = path_points(b1, b2)
    CACHE.mkdir(parents=True, exist_ok=True)
    out = dict(chi=chi, N=N, Nz=Nz, kstar=kstar, tip=float(hf.max()), h2=float(cf.w @ hf**2), R1=R1,
               residual=res0, b1=b1.tolist(), b2=b2.tolist(), M=M.tolist(), K=K.tolist(),
               q=pts.tolist(), s=s.tolist(), labels=labels, omega2=[], asymK=[], asymG=[])
    tag = f"chi{chi:g}_N{N}"
    for i, q in enumerate(pts):
        t = time.time()
        Kq = bp.hessian(q); Gq = bp.dtn(q)
        lam, _ = omega2(Kq, Gq)
        out["omega2"].append(np.sort(lam)[:NKEEP].tolist())
        out["asymK"].append(float(np.abs(Kq - Kq.conj().T).max()/np.abs(Kq).max()))
        out["asymG"].append(float(np.abs(Gq - Gq.conj().T).max()/np.abs(Gq).max()))
        if labels[i] in ('G', 'M', 'K'):
            np.savez(CACHE / f"{tag}_{labels[i]}.npz", K=Kq, G=Gq, q=q, h=hf, xy=cf.xy, A=A, N=N)
        print(f"{tag} q{i:02d} {labels[i]:1s} |q|={np.linalg.norm(q):.3f} w2[:6]={np.round(np.sort(lam)[:6], 5)} "
              f"{time.time()-t:.0f}s", flush=True)
        (ROOT / "data" / f"hex_bands_{tag}.json").write_text(json.dumps(out))
    return out


if __name__ == "__main__":
    a = sys.argv[1:]
    for j in range(0, len(a), 4):
        run(float(a[j]), int(a[j+1]), int(a[j+2]), float(a[j+3]))
