"""Symmetry analysis and theory comparison for the nonlinear bands (scripts/hex_bands.py output).

- Gamma: static Hessian (volume-conserving) and dynamical omega^2 classified by C6v irreps
  (characters of the grid permutation representation); compared with the amplitude-equation
  stiffnesses lambda = 2 kappa (kappa_A1 = 2 G A^2 - gamma A, kappa_E2 = 2[gamma A + (g - h) A^2],
  kappa_B1 = 3 gamma A) at the measured first-shell amplitude A = 2 R1.
- K and M: degeneracy pattern of the lowest levels.
- Acoustic branches: c^2 = omega^2/q^2 at the small-q points vs elasticity, c_T^2 = mu/rho_eff,
  c_L^2 = (B + mu)/rho_eff, with the exact Goldstone mass rho_eff = <grad h . G0^+ grad h>/2.
Usage: python scripts/hex_bands_analysis.py CHI N   -> data/hex_bands_analysis_chi<chi>_N<N>.json
"""
import json
import os
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from rosensweig_ld.hexcell import D6_GEN, close_group   # noqa: E402
from rosensweig_ld.hexbloch import omega2                # noqa: E402
from rosensweig_ld.bloch_or import t_K_prediction        # noqa: E402

CACHE = pathlib.Path(os.environ.get("CS_WORKDIR", "/tmp")) / ".cache" / "hex_bands"
CT = {  # C6v characters: E, C6, C3, C2, sigma_v (contains a first-star k_j), sigma_d
    'A1': (1, 1, 1, 1, 1, 1), 'A2': (1, 1, 1, 1, -1, -1), 'B1': (1, -1, 1, -1, 1, -1),
    'B2': (1, -1, 1, -1, -1, 1), 'E1': (2, 1, -1, -2, 0, 0), 'E2': (2, -1, -1, 2, 0, 0)}


def group_perms(N, A):
    """Permutation matrices (index arrays) and class labels of the 12 D6 operations."""
    G = close_group(D6_GEN)
    I, J = np.meshgrid(np.arange(N), np.arange(N), indexing='ij')
    ij = np.stack([I.ravel(), J.ravel()])
    B = 2*np.pi*np.linalg.inv(A).T
    star = [B[:, 0], B[:, 1], B[:, 0] + B[:, 1], B[:, 0] - B[:, 1]]
    out = []
    for g in G:
        img = (g @ ij) % N
        perm = img[0]*N + img[1]          # (P f)(g x) = f(x):  (P f)[perm] = f
        R = A @ g @ np.linalg.inv(A)
        if np.linalg.det(R) > 0:
            cls = {2: 0, 1: 1, -1: 2, -2: 3}[int(round(np.trace(R)))]
        else:
            fixes = any(np.allclose(R @ k, k) for k in star if abs(np.linalg.norm(k) - np.linalg.norm(B[:, 0])) < 1e-9)
            cls = 4 if fixes else 5
        out.append((perm, cls))
    return out


def classify(vals, vecs, perms, tol=1e-7):
    """Group eigenvalues into degenerate clusters and name the C6v irrep of each."""
    order = np.argsort(vals); vals, vecs = vals[order], vecs[:, order]
    res, i = [], 0
    while i < len(vals):
        j = i + 1
        while j < len(vals) and abs(vals[j] - vals[i]) < tol*max(1.0, abs(vals[i])):
            j += 1
        V = vecs[:, i:j]
        V = np.linalg.qr(V)[0]
        chi = np.zeros(6); cnt = np.zeros(6)
        for perm, cls in perms:
            PV = np.empty_like(V); PV[perm] = V
            chi[cls] += np.real(np.trace(V.conj().T @ PV)); cnt[cls] += 1
        chi /= cnt
        name = '+'.join(k for k, c in CT.items() for _ in range(int(round(np.dot(c, chi*cnt)/12)))) or '?'
        res.append((float(vals[i]), j - i, name))
        i = j
    return res


def wnl(chi, A):
    L = chi/(2 + chi)
    gam, g = 0.75*L, 5/16 - L**2
    h = (12*np.sqrt(3) - 15 + (2 - 37*np.sqrt(3))*L**2)/16
    G = g + 2*h
    return {'A1': 2*(2*G*A**2 - gam*A), 'E2': 2*(2*(gam*A + (g - h)*A**2)), 'B1': 2*3*gam*A}


def main(chi, N):
    tag = f"chi{chi:g}_N{N}"
    bands = json.loads((ROOT / "data" / f"hex_bands_{tag}.json").read_text())
    el = json.loads((ROOT / "data" / "hex_elastic.json").read_text())[str(float(chi))]
    out = {'chi': chi, 'N': N}
    # ---- Gamma
    d = np.load(CACHE / f"{tag}_G.npz")
    K, Gm, A = d['K'].real, d['G'].real, d['A']
    no = K.shape[0]
    perms = group_perms(N, A)
    Q = np.linalg.qr(np.eye(no) - 1.0/no)[0][:, :no-1]          # volume-conserving subspace
    Ks = 0.5*(K + K.T)
    lam, Y = np.linalg.eigh(Q.T @ Ks @ Q)
    stat = classify(lam, Q @ Y, perms)
    w2, V = omega2(K, Gm)
    dyn = classify(w2, V/np.linalg.norm(V, axis=0), perms)
    first = lambda lst, irr: next((v for v, m, n in lst if n == irr), None)
    A1 = 2*bands['R1']
    pred = wnl(chi, A1)
    out['gamma_static'] = {k: first(stat, k) for k in ('E1', 'B1', 'E2', 'A1')}
    out['gamma_dynamic'] = {k: first(dyn, k) for k in ('E1', 'B1', 'E2', 'A1')}
    out['gamma_wnl_2kappa'] = pred
    out['gamma_static_low'] = stat[:12]
    out['gamma_dynamic_low'] = dyn[:12]
    # ---- Goldstone mass and acoustic speeds
    h, xy = d['h'], d['xy']
    from rosensweig_ld.hexcell import HexCell
    cell = HexCell(chi, N=N, Nz=4, A=A, ops=[np.eye(2, dtype=int)])
    gx, gy = cell.H['x'] @ h, cell.H['y'] @ h
    Gp = np.linalg.pinv(0.5*(Gm + Gm.T), rcond=1e-10)
    rho = 0.5*(gx @ Gp @ gx + gy @ Gp @ gy)/no
    kst = bands['kstar']; h2 = bands['h2']
    out['rho_eff'] = float(rho); out['rho_lead'] = kst*h2/2
    mu, B = el['mu'], el['B']
    out['cT_elastic'] = float(np.sqrt(mu/rho)); out['cL_elastic'] = float(np.sqrt((B + mu)/rho))
    out['cT_lead'] = float(np.sqrt(kst)/2); out['cL_lead'] = float(np.sqrt(3*kst)/2)
    q = np.array(bands['q']); w = np.array(bands['omega2'])
    # slope from the two smallest-q points on each line: omega^2 = delta + c^2 q^2 (delta = discretization offset of the zero mode)
    for name, (i1, i2) in (('GM', (1, 2)), ('GK', (len(q) - 1, len(q) - 2))):
        q1, q2 = np.linalg.norm(q[i1]), np.linalg.norm(q[i2])
        c2 = (np.array(w[i2][:2]) - np.array(w[i1][:2]))/(q2**2 - q1**2)
        out[f'c_{name}'] = [float(np.sqrt(x)) if x > 0 else None for x in c2]
        out[f'c_{name}_q'] = [float(q1), float(q2)]
    out['goldstone_defect'] = float(w[0][0])
    # ---- K and M points
    for P in ('M', 'K'):
        dP = np.load(CACHE / f"{tag}_{P}.npz")
        wP, _ = omega2(dP['K'], dP['G'])
        wP = np.sort(wP)[:10]
        groups, i = [], 0
        while i < len(wP):
            j = i + 1
            while j < len(wP) and abs(wP[j] - wP[i]) < 1e-7*max(1, abs(wP[i])):
                j += 1
            groups.append((float(wP[i]), j - i)); i = j
        out[f'levels_{P}'] = groups
    out['tK_OR'] = float(t_K_prediction(bands['R1'], 0.0, chi/(2 + chi)))
    (ROOT / "data" / f"hex_bands_analysis_{tag}.json").write_text(json.dumps(out, indent=1))
    return out


if __name__ == "__main__":
    o = main(float(sys.argv[1]), int(sys.argv[2]))
    for k, v in o.items():
        if 'low' not in k:
            print(k, v)
