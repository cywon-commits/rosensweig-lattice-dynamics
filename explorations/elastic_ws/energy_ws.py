"""
energy_ws.py — free energy of the axisymmetric WS cell (uniform field), and a WS cell of
arbitrary radius R (lattice wavenumber k1 = j11/R).

Energy per area relative to the flat state, at fixed far field H1 (fixed applied flux):
    f[h] = (1/A) * int_0^1 dt  int ( kappa[t h] + t h - P_m[t h] ) h dA      (sigma = rho g = 1)
The path integral is exact if  kappa + h - P_m = delta F / delta h  (variational structure);
path independence is checked numerically.
Integrals over the disc use the Neumann Fourier–Bessel projection: (1/A) int g dA = (P g)_0.
"""
import numpy as np
from scipy.special import j0, j1, jn_zeros
from ws_axi import WSCell

GL_X, GL_W = np.polynomial.legendre.leggauss(12)
GL_T = 0.5*(GL_X+1); GL_W = 0.5*GL_W

class WSCellR(WSCell):
    """WS cell with general radius R (uniform field, deep layer)."""
    def __init__(self, chi, R=None, Nr=40, Nz=18):
        super().__init__(chi, Nr=Nr, Nz=Nz)
        if R is None: return
        self.R = R
        self.k = np.r_[0.0, jn_zeros(1, Nr-1)/R]
        r = R*(np.arange(Nr)+0.5)/Nr; self.r = r; k = self.k
        kr = np.outer(r, k)
        self.B = j0(kr); self.P = np.linalg.inv(self.B)
        B1 = -k[None, :]*j1(kr); B2 = -k[None, :]**2*j0(kr) + k[None, :]*j1(kr)/r[:, None]
        self.Dr = B1@self.P; self.Drr = B2@self.P; self.Dr_r = (B1/r[:, None])@self.P
        Ir, Iz = np.eye(Nr), np.eye(self.Nz)
        self.Fr = np.kron(self.Dr, Iz); self.Frr = np.kron(self.Drr, Iz); self.Fr_r = np.kron(self.Dr_r, Iz)
        self.Fz = np.kron(Ir, self.Dz); self.Fzz = np.kron(Ir, self.Dzz); self.Frz = np.kron(self.Dr, self.Dz)

    def mean(self, g):          # (1/A) int g dA
        return (self.P@g)[0]

    def residual(self, h, H1):
        return self.curvature(h) + h - self.pressure(h, H1)

    def energy(self, h, H1, path=None):
        """f = Delta F / A.  path(t) -> (h_t, dh_t/dt); default straight line t*h."""
        if path is None:
            path = lambda t: (t*h, h)
        f = 0.0
        for t, w in zip(GL_T, GL_W):
            ht, dht = path(t)
            f += w*self.mean(self.residual(ht, H1)*dht)
        return f

    def energy_split(self, h, H1):
        """exact surface + gravity parts, magnetic part by path integral (diagnostic)."""
        hp = self.Dr@h
        f_surf = self.mean(np.sqrt(1+hp**2)-1)
        f_grav = self.mean(0.5*h**2)
        f_mag = 0.0
        for t, w in zip(GL_T, GL_W):
            P = self.pressure(t*h, H1); f_mag -= w*self.mean((P - P.mean()*0)*h)
        return f_surf, f_grav, f_mag

    def iterate(self, h, H1, alpha=1.0, tol=1e-9, maxit=3000):
        for it in range(maxit):
            hn = (1-alpha)*h + alpha*self.T(h, H1)
            d = np.max(np.abs(hn-h)); h = hn
            if not np.all(np.isfinite(h)) or np.max(abs(h)) > 12: return h, it+1, False
            if d < tol: return h, it+1, True
        return h, maxit, False
