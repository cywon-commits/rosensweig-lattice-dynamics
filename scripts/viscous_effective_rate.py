"""Effective viscous rate of the lattice phonon on nonlinear hexagons.

    python scripts/viscous_effective_rate.py    -> data/viscous_effective_rate.json

One-mode equation for the translation mode t (viscous.projected_root, q -> 0, nu = k_c = 1):

    m Om^2 - sum_G |t_G|^2 dZ(|G|, Om) = m Q^2 ,   m = t^H G(zeta0)^-1 t .

The flat-layer impedance has dZ -> -2 i k Om for Om -> 0 and dZ -> -4 i k Om for Om -> infinity,
so in both limits the viscosity enters only through

    a = sum_G |t_G|^2 |G| / m      (k_c = 1; a = 1 for the first shell with G = |k|),

i.e. Om = -i Q^2 / (2 a) (diffusion) and Om = +-Q - 2 i a (propagation): the universal equation
with nu k_c^2 -> a nu k_c^2. The script evaluates a on the states of dn_viscous.py, the exact
merging point (Q_c, Om_c) of the one-mode equation, and the distances of the Bloch roots stored in
data/dn_viscous_*.npz from the universal equation with the rescaled rate.
"""
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar, brentq

from dn_viscous import upper_state, commit
from rosensweig_ld.viscous import impedance, universal_roots

DATA = Path(__file__).resolve().parents[1] / "data"


def one_mode(st):
    cell = st.cell
    k = np.linalg.norm(cell.G, axis=1)
    keep = k > 1e-12
    t = (1j * (cell.G @ np.array([0.0, 1.0])) * st.c)[keep]
    G = st.model.mobility(cell, st.c, np.zeros(2))[np.ix_(keep, keep)]
    return k[keep], np.abs(t) ** 2, float((t.conj() @ np.linalg.solve(G, t)).real)


def main():
    rows = []
    for mu, eps, mapped in ((1.5, -0.0065, False), (1.5, 0.0, False), (2.0, 0.1, True)):
        st = upper_state(mu, eps, mapped, 4)
        k, w, m = one_mode(st)
        a = float(w @ k / m)

        def Q2(s):                       # Q^2 of the overdamped root Om = -i s, 0 < s < 1
            Om = -1j * s
            return float((Om**2 - w @ (impedance(k, Om, 1.0, 1.0) + Om**2 / k) / m).real)

        r = minimize_scalar(lambda s: -Q2(s), bounds=(1e-4, 1 - 1e-9), method="bounded",
                            options=dict(xatol=1e-10))
        sc, Qc = float(r.x), float(np.sqrt(-r.fun))
        pairs = {}
        for Q in (0.3, 0.5, 0.7):
            lo = brentq(lambda s: Q2(s) - Q * Q, 1e-9, sc)
            hi = brentq(lambda s: Q2(s) - Q * Q, sc, 1 - 1e-12) if Q2(1 - 1e-12) < Q * Q else None
            pairs[Q] = (lo, hi)
        z = np.load(DATA / f"dn_viscous_mu{mu:g}_eps{eps:g}.npz")
        c = list(z["columns"])
        g = lambda n: z["table"][:, c.index(n)]
        Om, Ou, Q = g("Omega_re") + 1j * g("Omega_im"), g("Omega_univ_re") + 1j * g("Omega_univ_im"), g("Q")
        dist = np.array([min(abs(a * u - o) for u in universal_roots(q / a)) for o, q in zip(Om, Q)])
        fast = (np.abs(Om.real) < 0.02) & (Om.imag < -0.7)
        rows.append(dict(mu=mu, eps=eps, R=float(st.R), m=m, a=a, Q_c=Qc, Omega_c_im=-sc,
                         Q_c_rescaled=0.762539 * a, overdamped_pairs=pairs,
                         median_universal=float(np.median(abs(Om - Ou))), max_universal=float(abs(Om - Ou).max()),
                         median_rescaled=float(np.median(dist)), max_rescaled=float(dist.max()),
                         max_rescaled_without_fast=float(dist[~fast].max()),
                         median_rescaled_without_fast=float(np.median(dist[~fast])), n_fast=int(fast.sum())))
        print(json.dumps(rows[-1]), flush=True)
    (DATA / "viscous_effective_rate.json").write_text(json.dumps(dict(commit=commit(), rows=rows), indent=1))


if __name__ == "__main__":
    main()
