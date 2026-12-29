"""Viscous damping of the phonons of the hexagonal spike crystal (deep layer).

Leading order in the pattern amplitude R and in q/k_p: a phonon u(x, t) moves the
surface by -u . grad(zeta_0), so its flow lives on the three wavevectors q + k_j
with |q + k_j| ~ k_p.  The inviscid kinetic operator rho/|k| of the flat surface is
replaced by the exact linear viscous impedance of a flat deep layer at k_p,

    Z(k, w) = (rho/k) [ (2 nu k^2 - i w)^2 - 4 nu^2 k^4 sqrt(1 - i w / (nu k^2)) ],

(time dependence exp(-i w t); Z -> -rho w^2 / k for nu -> 0), while the static
elastic constants are unchanged.  Because the phonon mass is 3 k_p^2 R^2 rho/k_p,
the R^2 cancels again and every phonon branch c (c_T or c_L) obeys one universal
equation in  Omega = w / (nu k_p^2),  Q = c q / (nu k_p^2):

    Omega^2 + 4 i Omega + 4 [ sqrt(1 - i Omega) - 1 ] = Q^2 .

With w = sqrt(1 - i Omega) (Re w > 0) this is the quartic

    w^4 + 2 w^2 - 4 w + 1 + Q^2 = 0,     Omega = i (w^2 - 1).

Limits:  Q -> 0: Omega = -i Q^2 / 2  (diffusion D = c^2 / (2 nu k_p^2)), and a fast
root Omega -> -0.9126 i;  Q -> inf: Omega = Q - 2 i - sqrt(2)(1 - i) Q^(-1/2) + ...
(Lamb damping 2 nu k^2, reached slowly).  The two overdamped roots merge at
Q_c^2 = 4 x - (1 + x^2)^2 with x^3 + x - 1 = 0, i.e. Q_c = 0.76250, Omega_c = -0.53443 i.
This is the flat-surface critical damping (y_c = Q_c^2 / 4 = 0.1454) transferred to
the phonon with omega_0^2 -> c^2 q^2.
"""
import numpy as np


def impedance(k, omega, nu, rho=1.0):
    """Flat deep-layer viscous impedance Z(k, w); principal square root."""
    k = np.asarray(k, dtype=float)
    a = nu * k**2
    return (rho / k) * ((2 * a - 1j * omega) ** 2 - 4 * a**2 * np.sqrt(1 - 1j * omega / a))


def impedance_domega(k, omega, nu, rho=1.0):
    k = np.asarray(k, dtype=float)
    a = nu * k**2
    s = np.sqrt(1 - 1j * omega / a)
    return (rho / k) * (-2j * (2 * a - 1j * omega) + 2j * a / s)


def universal_roots(Q):
    """Physical roots Omega(Q) of the universal phonon equation (Re w > 0).

    Returns an array of the (generally two) roots sorted by real part, then by
    decay rate.
    """
    w = np.roots([1.0, 0.0, 2.0, -4.0, 1.0 + Q**2])
    w = w[w.real > 1e-12]
    om = 1j * (w**2 - 1)
    return om[np.lexsort((-om.imag, om.real))]


def critical_point():
    """(Q_c, Omega_c) where the two overdamped phonon roots merge."""
    x = np.roots([1.0, 0.0, 1.0, -1.0])
    x = x[np.abs(x.imag) < 1e-12].real[0]
    Qc2 = 4 * x - (1 + x**2) ** 2
    return np.sqrt(Qc2), -1j * (1 - x**2)


# --------------------------------------------- viscous Bloch problem on a static state
def viscous_bloch_root(state, q, nu, omega0, track, rho=1.0, tol=1e-12, maxit=60):
    """Complex frequency w of a phonon of a nonlinear static state with viscosity nu.

    The inviscid dynamics rho w^2 dzeta = G U'' dzeta (G = G(zeta0) on Bloch functions, the
    curved-surface mobility; U'' the full Hessian) is extended by the viscous part of the
    flat-layer impedance on every plane wave q + G,
        dZ(k, w) = Z(k, w) + rho w^2 / k,
    i.e. rho w^2 dzeta = G [U'' + dZ(w)] dzeta. The inertia and the elasticity are those of
    the curved state; the O(R) curvature correction to the viscous stress is not included.
    Solved by the secant method on f(w) = lambda(w) - rho w^2, lambda the eigenvalue of
    G [U'' + dZ(w)] whose eigenvector overlaps most with `track` (K-vector, e.g. the
    translation mode q_perp . grad zeta0). Returns (w, overlap)."""
    cell, model = state.cell, state.model
    q = np.asarray(q, float)
    k = np.linalg.norm(cell.G + q, axis=1)
    keep = k > 1e-12
    H = model.hessian(cell, state.c, q)[np.ix_(keep, keep)]
    Gm = model.mobility(cell, state.c, q)[np.ix_(keep, keep)]
    kk = k[keep]
    t = np.asarray(track)[keep]
    t = t / np.linalg.norm(t)

    def f(w):
        dZ = impedance(kk, w, nu, rho) + rho * w**2 / kk
        lam, X = np.linalg.eig(Gm @ (H + np.diag(dZ)))
        ov = np.abs(t.conj() @ (X / np.linalg.norm(X, axis=0)))
        i = int(np.argmax(ov))
        return lam[i] - rho * w**2, ov[i]

    w0, w1 = complex(omega0), complex(omega0) * (1 + 1e-4) + 1e-6j
    f0, _ = f(w0)
    for _ in range(maxit):
        f1, ov = f(w1)
        if f1 == f0:
            break
        w2 = w1 - f1 * (w1 - w0) / (f1 - f0)
        w0, f0, w1 = w1, f1, w2
        if abs(w1 - w0) < tol * max(1.0, abs(w1)):
            break
    _, ov = f(w1)
    return w1, ov


def projected_root(state, q, nu, track, omega0, c, rho=1.0, tol=1e-13, maxit=80):
    """One-mode projection of the viscous Bloch problem on the translation mode t = `track`:

        -m w^2 + sum_G |t_G|^2 dZ(|q + G|, w) + m c^2 q^2 = 0,   m = t^H G(zeta0)^-1 t,

    with the curved-state mass m, the inviscid speed c, and the flat-layer viscous impedance
    dZ = Z + rho w^2 / k on every harmonic of the mode. For a weak pattern (t on the first
    star only, G = |k|) it is the universal equation of (I-5); for a strong one the harmonics
    of the mode (|G| = sqrt3, 2, ... k_p) add their own, larger, viscous damping."""
    cell, model = state.cell, state.model
    q = np.asarray(q, float)
    k = np.linalg.norm(cell.G + q, axis=1)
    keep = k > 1e-12
    Gm = model.mobility(cell, state.c, q)[np.ix_(keep, keep)]
    t = np.asarray(track)[keep]
    m = float((t.conj() @ np.linalg.solve(Gm, t)).real)
    wts = np.abs(t) ** 2
    kk = k[keep]
    K = m * (c * np.linalg.norm(q)) ** 2

    def f(w):
        return -m * w**2 + np.sum(wts * (impedance(kk, w, nu, rho) + rho * w**2 / kk)) + K

    w0, w1 = complex(omega0), complex(omega0) * (1 + 1e-4) + 1e-7j
    f0 = f(w0)
    for _ in range(maxit):
        f1 = f(w1)
        if f1 == f0:
            break
        w0, f0, w1 = w1, f1, w1 - f1 * (w1 - w0) / (f1 - f0)
        if abs(w1 - w0) < tol * max(1.0, abs(w1)):
            break
    return w1
