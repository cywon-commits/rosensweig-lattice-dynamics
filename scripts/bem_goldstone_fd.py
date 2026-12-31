"""Goldstone residual of the exact discrete residual vs the continuum shape derivative (BEM).

    python scripts/bem_goldstone_fd.py BRANCH.npz EPS [--mesh n,p]  -> prints, data/bem_goldstone_fd_*.json

The translation t = Dx zeta0 is applied to the full-mesh discrete residual g = zeta + tension
- traction by a central difference (two full-mesh BEM assemblies, no C6v reduction); this is
the exact derivative of the discrete problem along t. The same quantity from the continuum
shape derivative (BEMBloch.goldstone) is printed alongside. If the exact one is also large,
the discrete height-on-fixed-nodes problem is itself not translation invariant (the
linearisation is not the cause).
"""

import json
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

from rosensweig_ld.bem.bloch import BEMBloch
from rosensweig_ld.bem.dn import BEMSurface
from rosensweig_ld.bem.mesh import HexMesh, interpolate
from rosensweig_ld.bem.static import BEMHex


class BEMHexFull(BEMHex):
    """The same discretisation on the full mesh (no C6v reduction): u = nodal zeta."""

    def __init__(self, *a, **k):
        super().__init__(*a, **k)
        N = self.mesh.N
        self.E = np.eye(N)
        self.rep = np.arange(N)
        self.N = self.M = N
        self.wmE = self.wm

    def _ops(self, u, kp):
        surf = BEMSurface(self.mesh, kp * u, sym=False, **self.bem_kw)
        Gl, Gu = surf.dn_matrices()
        G = lambda Mx: (lambda f: kp * (Mx @ f))
        d = lambda D, s=kp: (lambda f: s * (D @ f))
        return dict(z=u, surf=surf, Gl=Gl, Gu=Gu, Glf=G(Gl), Guf=G(Gu), dx=d(self.Dx), dy=d(self.Dy),
                    dxx=d(self.Dxx, kp**2), dxy=d(self.Dxy, kp**2), dyy=d(self.Dyy, kp**2))


def main(path, eps_t, mesh=None):
    d = np.load(path)
    mu, n, p = float(d["mu"]), int(d["n"]), float(d["p"])
    first = int(d["folds"][-1]) if "folds" in d.files and len(d["folds"]) else 0
    i = first + int(np.argmin(np.abs(d["eps"][first:] - eps_t)))
    eps, y = float(d["eps"][i]), d["y"][i]
    m = BEMHex(HexMesh(n, p), mu=mu, eps=eps)
    if mesh is not None and tuple(mesh) != (n, p):
        ma, (n, p) = m, (int(mesh[0]), float(mesh[1]))
        m = BEMHex(HexMesh(n, p), mu=mu, eps=eps)
        u0 = interpolate(ma.mesh, ma.E @ y[:-1], m.mesh.xy)[m.rep]
        y, ok, _ = m.solve(u0, 1.0, lam0=y[-1])
        assert ok, "static re-solve on the new mesh failed"
    mf = BEMHexFull(m.mesh, mu=mu, eps=eps)
    z = m.E @ y[:-1]
    t = m.Dx @ z
    r = np.linalg.norm(m.mesh.xy, axis=1)
    T0 = time.time()
    h = 1e-5 / np.abs(t).max()
    parts = []
    for s in (1, -1):
        zeta, xi, f, ten = mf.fields(z + s * h * t, 1.0, tangent=False)
        parts.append((ten.v, f.v))
    dten = (parts[0][0] - parts[1][0]) / (2 * h)
    dtr = (parts[0][1] - parts[1][1]) / (2 * h)
    ex = t + dten - dtr
    nt = np.linalg.norm(t)
    R, _ = BEMBloch(m, y, 1.0, np.array([0.1, 0.0])).goldstone()
    out = dict(mu=mu, eps=eps, n=n, p=p, N=int(m.mesh.N), R=m.R(y[:-1], 1.0),
               exact=float(np.linalg.norm(ex) / nt), continuum=float(np.linalg.norm(R[:, 0]) / nt),
               exact_minus_continuum=float(np.linalg.norm(R[:, 0] - ex) / nt),
               tension_part=float(np.linalg.norm(dten) / nt), traction_part=float(np.linalg.norm(dtr) / nt),
               tip_share_r_lt_0p006=float(np.linalg.norm(ex[r < 0.006]) / np.linalg.norm(ex)),
               nearest_node_to_tip=float(np.sort(r)[1]), seconds=time.time() - T0)
    try:
        out["commit"] = subprocess.check_output(["git", "rev-parse", "--short", "HEAD"], text=True,
                                                cwd=Path(__file__).resolve().parent).strip()
    except Exception:
        pass
    print(json.dumps(out, indent=1))
    p_out = Path(__file__).resolve().parents[1] / "data" / f"bem_goldstone_fd_mu{mu:g}_n{n}_p{p:g}_eps{eps:.3f}.json"
    p_out.write_text(json.dumps(out, indent=1))
    print("wrote", p_out)


if __name__ == "__main__":
    a = sys.argv[1:]
    ms = a[a.index("--mesh") + 1] if "--mesh" in a else None
    main(a[0], float(a[1]), None if ms is None else tuple(float(v) for v in ms.split(",")))
