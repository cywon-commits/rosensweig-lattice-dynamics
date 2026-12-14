"""Resolution of the D6 equilibrium vs N: tip, energy, and the spectral tail |h_G| by shell.

Usage: python scripts/hex_spectrum_convergence.py CHI AMP NZ N1 N2 ...  -> data/hex_spectrum_chi<chi>.json
"""
import json
import pathlib
import sys
import time

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from rosensweig_ld.hexcell import HexCell   # noqa: E402

A0 = 4*np.pi/np.sqrt(3)*np.array([[1.0, 0.5], [0.0, np.sqrt(3)/2]])


def spectrum(cell, h):
    N = cell.N
    hf = h[cell.orb].reshape(N, N)
    F = np.fft.fft2(hf)/N**2
    m = np.fft.fftfreq(N)*N
    M1, M2 = np.meshgrid(m, m, indexing='ij')
    g = np.hypot(cell.Bv[0, 0]*M1 + cell.Bv[0, 1]*M2, cell.Bv[1, 0]*M1 + cell.Bv[1, 1]*M2)
    g = np.minimum(g, cell.Gmag)          # minimal-|G| representative
    b = np.linalg.norm(cell.Bv[:, 0])
    shells = np.round(g/b, 3)
    out = {}
    for s in np.unique(shells):
        out[float(s)] = float(np.abs(F[shells == s]).max())
    return out


def main(chi, amp, Nz, Ns):
    kst = json.loads((ROOT / "data" / "hex_elastic.json").read_text())[str(float(chi))]["kstar"]
    res = []
    for N in Ns:
        t = time.time()
        c = HexCell(chi, N=N, Nz=Nz, A=A0/kst, ops='D6')
        b1, b2 = c.Bv[:, 0], c.Bv[:, 1]
        h, it, ok = c.anderson(amp*c.star([b1, b2, b1 + b2]), tol=1e-11)
        sp = spectrum(c, h)
        ks = sorted(sp)
        tail = max(sp[k] for k in ks if k > 0.8*max(ks))
        r = dict(N=N, Nz=Nz, ok=bool(ok), it=it, tip=float(h.max()), trough=float(h.min()), f=float(c.energy(h)),
                 first=sp[1.0], tail=tail, spectrum=sp, time=time.time() - t)
        res.append(r)
        print(f"N={N} ok={ok} it={it} tip={r['tip']:.4f} f={r['f']:.6f} |h_1|={r['first']:.4f} tail={tail:.2e} {r['time']:.0f}s", flush=True)
        (ROOT / "data" / f"hex_spectrum_chi{chi:g}.json").write_text(json.dumps(res))
    return res


if __name__ == "__main__":
    a = sys.argv[1:]
    main(float(a[0]), float(a[1]), int(a[2]), [int(x) for x in a[3:]])
