"""
ws_axi.py — axisymmetric Wigner–Seitz cell for the 3D Rosensweig (hexagon) pattern.

Units: l_c = sqrt(sigma/rho g) = 1, pressure sqrt(rho g sigma) = 1, mu0 = 1.
Cell: 0 <= r <= R, R = j_{1,1} (first zero of J1) so that the first Neumann
Fourier–Bessel mode J0(k_1 r) has k_1 = 1 = q_c.  Wall r = R: H_r = 0, h'(R) = 0
(the mirror planes of the hexagonal cell replaced by a circle of ~equal area).
Deep linear ferrofluid (chi, mu = 1+chi) below z = h(r), vacuum above.

Magnetostatics (given h): perturbation potentials phi1' (fluid), phi2' (vacuum)
on surface-following layers  z = z0(r) + zeta w(r), zeta in [0,1]:
  fluid: z in [-D, h],  vacuum: z in [h, Z].
Radial: collocation in the Neumann Fourier–Bessel basis J0(k_n r).
Vertical: Chebyshev.  Outer boundaries: exact Dirichlet-to-Neumann (e^{+-k_n z}).

Shape (given magnetic pressure): kappa + h - P_m = C, volume <h> = 0 (c_0 = 0),
kappa = -(h''/s^3 + h'/(r s)),  s = sqrt(1+h'^2).
P_m = chi |H|^2/2 + chi^2 H_n^2/2  (fluid side).
"""
import numpy as np
from scipy.special import j0, j1, jn_zeros

def cheb(N):
    x = np.cos(np.pi*np.arange(N)/(N-1))
    c = np.r_[2, np.ones(N-2), 2]*(-1)**np.arange(N)
    X = np.tile(x, (N, 1)).T
    dX = X - X.T
    Dm = np.outer(c, 1/c)/(dX + np.eye(N))
    Dm -= np.diag(Dm.sum(1))
    return Dm, x

class WSCell:
    def __init__(self, chi, Nr=40, Nz=18, D=None, rho_pts='uniform'):
        self.chi = chi; self.mu = 1+chi
        self.Lam = chi/(2+chi)
        self.Nr, self.Nz = Nr, Nz
        self.R = jn_zeros(1, 1)[0]
        self.k = np.r_[0.0, jn_zeros(1, Nr-1)/self.R]
        R = self.R
        self.r = R*(np.arange(Nr)+0.5)/Nr
        r, k = self.r, self.k
        kr = np.outer(r, k)
        self.B = j0(kr)
        self.P = np.linalg.inv(self.B)
        B1 = -k[None, :]*j1(kr)
        B2 = -k[None, :]**2*j0(kr) + k[None, :]*j1(kr)/r[:, None]
        self.Dr = B1@self.P
        self.Drr = B2@self.P
        self.Dr_r = (B1/r[:, None])@self.P
        Dc, x = cheb(Nz)
        # map x in [-1,1] (x[0]=1) to zeta in [0,1] with zeta = (1-x)/2 -> zeta[0]=0
        self.zeta = (1-x)/2
        self.Dz = -2*Dc
        self.Dzz = self.Dz@self.Dz
        self.Hc = np.sqrt(2*(self.mu+1)/self.mu)/(self.mu-1)
        self.D = D
        Ir, Iz = np.eye(Nr), np.eye(Nz)
        self.Fr = np.kron(self.Dr, Iz); self.Frr = np.kron(self.Drr, Iz); self.Fr_r = np.kron(self.Dr_r, Iz)
        self.Fz = np.kron(Ir, self.Dz); self.Fzz = np.kron(Ir, self.Dzz); self.Frz = np.kron(self.Dr, self.Dz)

    # ---- helpers
    def coef(self, f): return self.P@f
    def grid(self): return self.r

    def layer_ops(self, z0, z0p, z0pp, w, wp, wpp):
        """Laplacian matrix on a layer (Nr*Nz), index = i*Nz + j."""
        Nr, Nz = self.Nr, self.Nz
        Ir, Iz = np.eye(Nr), np.eye(Nz)
        zeta = self.zeta
        W = np.repeat(w, Nz); Wp = np.repeat(wp, Nz); Wpp = np.repeat(wpp, Nz)
        Z0p = np.repeat(z0p, Nz); Z0pp = np.repeat(z0pp, Nz)
        ZE = np.tile(zeta, Nr); RR = np.repeat(self.r, Nz)
        S = (Z0p + ZE*Wp)/W
        Sz = Wp/W
        Sr = (Z0pp + ZE*Wpp)/W - (Z0p + ZE*Wp)*Wp/W**2
        Fr, Frr, Fr_r, Fz, Fzz, Frz = self.Fr, self.Frr, self.Fr_r, self.Fz, self.Fzz, self.Frz
        Lap = (Frr - 2*S[:, None]*Frz + (S**2 + 1/W**2)[:, None]*Fzz
               - (Sr - S*Sz)[:, None]*Fz + Fr_r - (S/RR)[:, None]*Fz)
        dz = Fz/W[:, None]                      # d/dz
        dr = Fr - S[:, None]*Fz                 # d/dr at fixed z
        return Lap, dz, dr

    def magnetics(self, h, H1=None):
        chi, mu = self.chi, self.mu
        H1 = self.Hc if H1 is None else H1
        M = chi*H1
        Nr, Nz = self.Nr, self.Nz
        n = Nr*Nz
        hp, hpp = self.Dr@h, self.Drr@h
        D = self.D if self.D is not None else 2.0 + max(0.0, -h.min())
        Ztop = max(0.0, h.max()) + 2.0
        Lf, dzf, drf = self.layer_ops(-D*np.ones(Nr), 0*h, 0*h, h + D, hp, hpp)
        La, dza, dra = self.layer_ops(h, hp, hpp, Ztop - h, -hp, -hpp)
        A = np.zeros((2*n, 2*n)); rhs = np.zeros(2*n)
        A[:n, :n] = Lf; A[n:, n:] = La
        idx = lambda i, j: i*Nz + j
        bot = [idx(i, 0) for i in range(Nr)]; topf = [idx(i, Nz-1) for i in range(Nr)]
        ifa = [idx(i, 0) for i in range(Nr)]; topa = [idx(i, Nz-1) for i in range(Nr)]
        K = self.k
        # fluid bottom (zeta=0): DtN in coefficient space; mode 0 -> Dirichlet gauge
        Pb = self.P
        rows = np.zeros((Nr, 2*n))
        Vb = np.zeros((Nr, n)); Vb[np.arange(Nr), bot] = 1        # values at bottom
        dzb = dzf[bot, :]
        for m in range(Nr):
            if m == 0:
                rows[m, :n] = Pb[0]@Vb
            else:
                rows[m, :n] = Pb[m]@(dzb - K[m]*Vb)
        A[bot, :] = rows
        # vacuum top (zeta=1): DtN, all modes (mode 0 -> Neumann)
        rows = np.zeros((Nr, 2*n))
        Vt = np.zeros((Nr, n)); Vt[np.arange(Nr), topa] = 1
        dzt = dza[topa, :]
        for m in range(Nr):
            rows[m, n:] = Pb[m]@(dzt + K[m]*Vt)
        A[[n+t for t in topa], :] = rows
        # interface: continuity at fluid top rows, flux at vacuum interface rows
        rows = np.zeros((Nr, 2*n)); rr = np.zeros(Nr)
        rows[np.arange(Nr), topf] = 1; rows[np.arange(Nr), [n+t for t in ifa]] = -1
        rr[:] = -M*h
        A[topf, :] = rows; rhs[topf] = rr
        rows = np.zeros((Nr, 2*n))
        rows[:, :n] = mu*(dzf[topf, :] - hp[:, None]*drf[topf, :])
        rows[:, n:] = -(dza[ifa, :] - hp[:, None]*dra[ifa, :])
        A[[n+t for t in ifa], :] = rows; rhs[[n+t for t in ifa]] = 0
        sol = np.linalg.solve(A, rhs)
        p1 = sol[:n]
        Hz = H1 - dzf[topf, :]@p1
        Hr = -drf[topf, :]@p1
        s = np.sqrt(1+hp**2)
        Hn = (Hz - hp*Hr)/s
        return Hr, Hz, Hn

    def pressure(self, h, H1=None):
        Hr, Hz, Hn = self.magnetics(h, H1)
        c = self.chi
        return 0.5*c*(Hr**2+Hz**2) + 0.5*c**2*Hn**2

    def curvature(self, h):
        hp, hpp, hr = self.Dr@h, self.Drr@h, self.Dr_r@h
        s = np.sqrt(1+hp**2)
        return -(hpp/s**3 + hr/s)

    def shape(self, Pm, h0, tol=1e-12, maxit=40):
        Nr = self.Nr
        h = h0.copy(); C = -(self.P[0]@Pm)
        for _ in range(maxit):
            hp, hpp, hr = self.Dr@h, self.Drr@h, self.Dr_r@h
            s = np.sqrt(1+hp**2)
            kap = -(hpp/s**3 + hr/s)
            R = kap + h - Pm - C
            dk = -(self.Drr/s[:, None]**3 - (3*hpp*hp/s**5)[:, None]*self.Dr
                   + self.Dr_r/s[:, None] - (hr*hp/s**3)[:, None]*self.Dr)
            J = np.zeros((Nr+1, Nr+1))
            J[:Nr, :Nr] = dk + np.eye(Nr); J[:Nr, Nr] = -1; J[Nr, :Nr] = self.P[0]
            d = np.linalg.solve(J, -np.r_[R, self.P[0]@h])
            h += d[:Nr]; C += d[Nr]
            if np.max(np.abs(d[:Nr])) < tol: break
        return h

    def T(self, h, H1=None):
        return self.shape(self.pressure(h, H1), h)
