"""Bulk and shear moduli of the hexagonal Rosensweig crystal from the full nonlinear static solver.

Method (results in data/hex_elastic.json, figure figures/fig_hex_elasticity.py):
1. D6-reduced hexagonal cell, lattice wavenumber k (A = A0/k), far field M = M_c (H1 = Hc).
   Self-consistent cycle field -> shape -> magnetization accelerated by Anderson mixing.
2. Isotropic dilation scan f(k) (energy per area, path integral HexCell.energy);
   quartic fit -> stress-free k*, bulk modulus B = k*^2 f''(k*)/4.
3. At k*: area-preserving pure shear F = diag(1+e, 1/(1+e)), e = 0, +-0.02, +-0.04, C2v-reduced cell
   (internal relaxation included); cubic fit f = f0 + 2 mu s^2 + c3 s^3, s = ln(1+e). lambda = B - mu.
4. Leading order (weakly nonlinear): mu_lead = k*^2 <h^2>/8, B_lead = k*^2 <h^2>/4, lambda = mu (Cauchy).

Usage: python scripts/hex_elastic.py CHI N NZ KMIN KMAX AMP   (one chi per call; merges into the JSON)
  chi=0.5: 0.5 24 12 0.97 1.03 0.22
  chi=1  : 1.0 24 12 0.90 1.02 0.45
  chi=2  : 2.0 30 14 0.84 0.96 0.80
Runtime: minutes (chi<=1, N=24) to about an hour (chi=2, N=30) on a laptop core.
"""
import json
import pathlib
import sys

import numpy as np

from rosensweig_ld.hexcell import HexCell

A0 = 4*np.pi/np.sqrt(3)*np.array([[1.0, 0.5], [0.0, np.sqrt(3)/2]])
OUT = pathlib.Path(__file__).resolve().parents[1] / "data" / "hex_elastic.json"


def first_star(cell):
    """Three shortest reciprocal vectors (one of each +-pair) of the cell."""
    B = cell.Bv
    cands = [(B @ np.array([n1, n2]), n1, n2) for n1 in (-1, 0, 1) for n2 in (-1, 0, 1) if (n1, n2) != (0, 0)]
    gmin = min(np.linalg.norm(g) for g, *_ in cands)
    star = []
    for g, *_ in cands:
        if abs(np.linalg.norm(g) - gmin) < 1e-9*gmin and not any(np.allclose(g, -s) for s in star):
            star.append(g)
    return star


def solve(chi, N, Nz, A, ops, amp, h0=None):
    cell = HexCell(chi, N=N, Nz=Nz, A=A, ops=ops)
    if h0 is None:
        h0 = amp*cell.star(first_star(cell))   # fresh guess at every point (warm starts can fall to the flat state)
    h, it, ok = cell.anderson(h0, m=6, tol=1e-10)
    return cell, h, cell.energy(h), it, ok


def run(chi, N, Nz, kmin, kmax, amp):
    scan = []
    for k in np.linspace(kmin, kmax, 7):
        cell, h, f, it, ok = solve(chi, N, Nz, A0/k, 'D6', amp)
        scan.append([float(k), float(f), float(cell.mean(h**2)), float(h.max()), it, bool(ok)])
        print(f"k={k:.3f} f={f:.10f} tip={h.max():.4f} it={it} ok={ok}", flush=True)
    s = np.array([r[:2] for r in scan])
    p = np.polyfit(s[:, 0], s[:, 1], 4)
    r = np.roots(np.polyder(p)); r = r[np.isreal(r)].real
    kstar = float(r[np.argmin(np.abs(r - s[np.argmin(s[:, 1]), 0]))])
    B = kstar**2*np.polyval(np.polyder(p, 2), kstar)/4

    cell, h, fD6, _, _ = solve(chi, N, Nz, A0/kstar, 'D6', amp)
    h2 = float(cell.mean(h**2))
    shear = []
    for e in (-0.04, -0.02, 0.0, 0.02, 0.04):
        F = np.diag([1 + e, 1/(1 + e)])
        _, _, f, it, ok = solve(chi, N, Nz, F @ A0/kstar, 'C2v', amp)
        shear.append([e, float(f), it, bool(ok)])
        print(f"e={e:+.2f} f={f:.10f} it={it} ok={ok}", flush=True)
    sh = np.array([r[:2] for r in shear])
    q = np.polyfit(np.log(1 + sh[:, 0]), sh[:, 1], 3)
    mu, c3 = q[1]/2, q[0]
    lam = B - mu
    res = dict(chi=chi, N=N, Nz=Nz, scan=scan, kstar=kstar, B=float(B), h2=h2, fD6=float(fD6), shear=shear,
               mu=float(mu), lam=float(lam), c3=float(c3), mu_lead=kstar**2*h2/8, B_lead=kstar**2*h2/4,
               cauchy=float(lam/mu), poisson=float(lam/(lam + 2*mu)))
    return res


if __name__ == "__main__":
    chi, N, Nz, kmin, kmax, amp = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), *map(float, sys.argv[4:7])
    res = run(chi, N, Nz, kmin, kmax, amp)
    data = json.loads(OUT.read_text()) if OUT.exists() else {}
    data[str(chi)] = res
    OUT.write_text(json.dumps(data, indent=1))
    print({k: res[k] for k in ("kstar", "B", "mu", "cauchy", "poisson")})
