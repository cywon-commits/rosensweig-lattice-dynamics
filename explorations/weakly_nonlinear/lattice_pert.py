"""Order-by-order perturbation expansion of the ferrohydrostatic free surface on a
2D Fourier lattice (deep linear ferrofluid below, vacuum above), sigma=rho g=mu0=1.

Lattice: wavevectors n1*k1 + n2*k2, k1=(1,0), k2=(cos th, sin th).
Surface h = sum_j eps^j h_j ;  h_1 = sum of given resonant (|k|=1) Fourier amplitudes.
Non-resonant harmonics are slaved order by order; the resonant surface amplitudes
are NOT changed beyond O(eps) (amplitude definition).  The pressure residual on the
resonant modes at each order gives the amplitude-equation coefficients.

Fourier convention: f(x) = sum_m f_m e^{i k_m.x};  a cosine amplitude A has f_{+-k} = A/2.
"""
import numpy as np
from itertools import product

ORD = 3

class Lattice:
    def __init__(self, th):
        self.k1 = np.array([1.0, 0.0]); self.k2 = np.array([np.cos(th), np.sin(th)])
    def kv(self, m): return m[0]*self.k1 + m[1]*self.k2
    def K(self, m): return float(np.hypot(*self.kv(m)))

def zero(): return [dict() for _ in range(ORD+1)]

def add(*S):
    out = zero()
    for s_ in S:
        for j in range(ORD+1):
            for m, v in s_[j].items():
                out[j][m] = out[j].get(m, 0) + v
    return out

def scal(c, S):
    return [{m: c*v for m, v in d.items()} for d in S]

def mul(S, T):
    out = zero()
    for i in range(ORD+1):
        if not S[i]: continue
        for j in range(ORD+1-i):
            if not T[j]: continue
            d = out[i+j]
            for m1, v1 in S[i].items():
                for m2, v2 in T[j].items():
                    m = (m1[0]+m2[0], m1[1]+m2[1])
                    d[m] = d.get(m, 0) + v1*v2
    return out

def const(c):
    s_ = zero(); s_[0][(0, 0)] = c; return s_

class Solver:
    def __init__(self, mu, th, H1scale=1.0):
        self.mu = mu; self.chi = mu-1; self.L = Lattice(th)
        self.Hc = np.sqrt(2*(mu+1)/mu)/(mu-1)
        self.H1 = self.Hc*H1scale; self.H2 = mu*self.H1
        self.M = self.chi*self.H1

    def dx(self, S, comp):
        return [{m: 1j*self.L.kv(m)[comp]*v for m, v in d.items()} for d in S]

    def resonant(self, m):
        return m != (0, 0) and abs(self.L.K(m)-1) < 1e-9

    def residuals(self, h, a, b):
        """h, a, b: series (a,b: potential amplitudes; mode (0,0) = additive constant)."""
        mu, chi, H1, H2 = self.mu, self.chi, self.H1, self.H2
        hp = [const(1.0), h]
        for n in range(2, ORD+1): hp.append(mul(hp[-1], h))
        fact = [1, 1, 2, 6]
        def expfac(Kc):   # e^{Kc h} as series
            return add(*[scal(Kc**n/fact[n], hp[n]) for n in range(ORD+1)])
        cacheP, cacheM = {}, {}
        def pot(coef, sign, deriv):
            """sum_j eps^j sum_m c_jm E^m * (deriv factor) * e^{sign K h}, evaluated at z=h."""
            out = zero()
            for j in range(1, ORD+1):
                for m, c in coef[j].items():
                    if c == 0: continue
                    Km = self.L.K(m)
                    if m == (0, 0):
                        if deriv == 'phi': out[j][m] = out[j].get(m, 0) + c
                        continue
                    cache = cacheP if sign > 0 else cacheM
                    if Km not in cache: cache[Km] = expfac(sign*Km)
                    ef = cache[Km]
                    if deriv == 'phi': f = c
                    elif deriv == 'z': f = c*sign*Km
                    else: f = c*1j*self.L.kv(m)[deriv]
                    for i in range(ORD+1-j):
                        for mm, v in ef[i].items():
                            key = (m[0]+mm[0], m[1]+mm[1])
                            out[i+j][key] = out[i+j].get(key, 0) + f*v
            return out
        phi1 = add(scal(-H1, h), pot(a, +1, 'phi'))
        phi2 = add(scal(-H2, h), pot(b, -1, 'phi'))
        dz1 = add(const(-H1), pot(a, +1, 'z')); dz2 = add(const(-H2), pot(b, -1, 'z'))
        dx1, dy1 = pot(a, +1, 0), pot(a, +1, 1)
        dx2, dy2 = pot(b, -1, 0), pot(b, -1, 1)
        hx, hy = self.dx(h, 0), self.dx(h, 1)
        bc1 = add(phi1, scal(-1, phi2))
        f1 = add(dz1, scal(-1, mul(hx, dx1)), scal(-1, mul(hy, dy1)))
        f2 = add(dz2, scal(-1, mul(hx, dx2)), scal(-1, mul(hy, dy2)))
        bc2 = add(scal(mu, f1), scal(-1, f2))
        Hx, Hy, Hz = scal(-1, dx1), scal(-1, dy1), scal(-1, dz1)
        g = add(mul(hx, hx), mul(hy, hy))
        inv = add(const(1.0), scal(-1, g))            # 1/(1+g), g=O(eps^2)
        isq = add(const(1.0), scal(-0.5, g))           # (1+g)^{-1/2}
        Hn = add(Hz, scal(-1, mul(hx, Hx)), scal(-1, mul(hy, Hy)))
        Hn2 = mul(mul(Hn, Hn), inv)
        Hsq = add(mul(Hx, Hx), mul(Hy, Hy), mul(Hz, Hz))
        Pm = add(scal(chi/2, Hsq), scal(chi**2/2, Hn2))
        kap = scal(-1, add(self.dx(mul(hx, isq), 0), self.dx(mul(hy, isq), 1)))
        press = add(kap, h, scal(-1, Pm))
        return bc1, bc2, press

    def solve(self, h1):
        """h1: dict of resonant Fourier amplitudes at O(eps).
        Returns resonant pressure residual per order: list of dicts."""
        mu, chi, H1, M = self.mu, self.chi, self.H1, self.M
        h = zero(); h[1] = dict(h1)
        a, b = zero(), zero()
        Fres = [dict() for _ in range(ORD+1)]
        for j in range(1, ORD+1):
            R1, R2, R3 = [r[j] for r in self.residuals(h, a, b)]
            modes = set(R1) | set(R2) | set(R3)
            for m in modes:
                r1, r2, r3 = R1.get(m, 0), R2.get(m, 0), R3.get(m, 0)
                if m == (0, 0):
                    a[j][m] = -r1; continue
                K = self.L.K(m)
                if self.resonant(m):
                    # h fixed (already included in residual); solve potentials
                    Amat = np.array([[1, -1], [mu*K, K]], dtype=complex)
                    av, bv = np.linalg.solve(Amat, -np.array([r1, r2], dtype=complex))
                    a[j][m], b[j][m] = av, bv
                    Fres[j][m] = r3 + chi*mu*H1*K*av
                else:
                    Amat = np.array([[1, -1, M], [mu*K, K, 0], [chi*mu*H1*K, 0, 1+K**2]], dtype=complex)
                    av, bv, hv = np.linalg.solve(Amat, -np.array([r1, r2, r3], dtype=complex))
                    a[j][m], b[j][m] = av, bv
                    h[j][m] = h[j].get(m, 0) + hv
        self.h, self.a, self.b = h, a, b
        return Fres


def cos_modes(amps):
    """amps: dict {(n1,n2): A} cosine amplitudes -> Fourier dict."""
    d = {}
    for m, A in amps.items():
        d[m] = d.get(m, 0) + A/2
        mm = (-m[0], -m[1]); d[mm] = d.get(mm, 0) + A/2
    return d

def coeffs(mu, th, H1scale=1.0, cross=(0, 1)):
    """Amplitude-equation coefficients in the form
       0 = eps A1 + gamma A2 A3 - g A1^3 - h (A2^2 + A3^2) A1   (hexagon lattice, th=120deg)
    with eps = r^2 - 1.  Here F (Fourier coeff on +k1) = (1-r^2)A1 + F2 + F3 -> eps A1 = F2+F3 per unit (A/2)..."""
    S = Solver(mu, th, H1scale)
    # self-coupling: single mode
    F = S.solve(cos_modes({(1, 0): 1.0}))
    g = F[3][(1, 0)].real      # (r^2-1)A1 = F2+F3 in Fourier units (A=1 -> h_k=1/2)
    F1 = F[1][(1, 0)].real     # = 1 - r^2
    # cross-coupling with mode `cross`
    F = S.solve(cos_modes({(1, 0): 1.0, cross: 1.0}))
    hcr = F[3][(1, 0)].real - g
    return F1, g, hcr

if __name__ == '__main__':
    for mu in [2.0, 3.0, 7.0]:
        Lam = (mu-1)/(mu+1)
        F1, g, h = coeffs(mu, 2*np.pi/3)
        print(f"mu={mu}  F1={F1:.3e}  g={g:.10f}  (5/16-L^2={5/16-Lam**2:.10f})  h120={h:.10f}")
