"""
magnet_axi.py — axisymmetric ferrofluid layer (finite depth d) in a wide cylindrical
dish, under a uniform bias field plus the field of a small magnet (point dipole)
below the dish.  Units as in ws_axi.py (l_c = 1, sqrt(rho g sigma) = 1, mu0 = 1).

Geometry: fluid  -d < z < h(r);  vacuum above and below; dish wall r = R
(computational: induced potential Neumann at R, h'(R) = 0).
Applied (vacuum) field H_a = -grad phi_a:
   phi_a = -Ha0 z + (m/4pi) (z - zm)/rho^3,  rho^2 = r^2 + (z-zm)^2   (dipole along +z at z = zm < -d)
Induced potential phi' (bound charges on the two fluid boundaries) solved on
surface-following layers [fluid: z in (-d, h)], [vacuum: z in (h, Z)] with
exact DtN closures: below z = -d (vacuum, e^{+k z}) and above Z (e^{-k z}).
"""
import numpy as np
from ws_axi import WSCell, cheb
from scipy.special import j0, j1, jn_zeros

class MagnetDish(WSCell):
    def __init__(self, chi, R=20.0, d=3.0, Nr=64, Nz=14):
        super().__init__(chi, Nr=Nr, Nz=Nz)
        # rebuild radial basis for a general radius R
        self.R = R
        self.k = np.r_[0.0, jn_zeros(1, Nr-1)/R]
        r = R*(np.arange(Nr)+0.5)/Nr; self.r = r; k = self.k
        kr = np.outer(r, k)
        self.B = j0(kr); self.P = np.linalg.inv(self.B)
        B1 = -k[None, :]*j1(kr); B2 = -k[None, :]**2*j0(kr) + k[None, :]*j1(kr)/r[:, None]
        self.Dr = B1@self.P; self.Drr = B2@self.P; self.Dr_r = (B1/r[:, None])@self.P
        Ir, Iz = np.eye(Nr), np.eye(Nz)
        self.Fr = np.kron(self.Dr, Iz); self.Frr = np.kron(self.Drr, Iz); self.Fr_r = np.kron(self.Dr_r, Iz)
        self.Fz = np.kron(Ir, self.Dz); self.Fzz = np.kron(Ir, self.Dzz); self.Frz = np.kron(self.Dr, self.Dz)
        self.d = d
        self.Ha0c = self.mu*np.sqrt(2*(1+1/self.mu))/chi      # applied field at deep-layer criticality
        self.set_field(0.9, 0.0, -d-4.0)

    def set_field(self, r0, delta, zm):
        """r0 = Ha0/Ha0c (bias, flat-layer M/M_c); delta = extra on-axis applied field at z=0 in units of Ha0c."""
        self.r0, self.delta, self.zm = r0, delta, zm
        self.Ha0 = r0*self.Ha0c
        self.m4pi = delta*self.Ha0c*abs(zm)**3/2.0          # m/(4 pi)

    def Ha(self, r, z):
        dz = z - self.zm; rho2 = r**2 + dz**2; rho5 = rho2**2.5
        Hr = self.m4pi*3*r*dz/rho5
        Hz = self.Ha0 + self.m4pi*(2*dz**2 - r**2)/rho5
        return Hr, Hz

    def r_local(self, z=0.0):
        """local flat-layer criterion M_loc/M_c using the vertical applied field at the surface."""
        Hr, Hz = self.Ha(self.r, z*np.ones_like(self.r))
        return Hz/self.Ha0c

    def magnetics(self, h, H1=None):
        chi, mu = self.chi, self.mu
        Nr, Nz = self.Nr, self.Nz; n = Nr*Nz; d = self.d
        hp, hpp = self.Dr@h, self.Drr@h
        Ztop = max(0.0, h.max()) + 2.0
        Lf, dzf, drf = self.layer_ops(-d*np.ones(Nr), 0*h, 0*h, h + d, hp, hpp)
        La, dza, dra = self.layer_ops(h, hp, hpp, Ztop - h, -hp, -hpp)
        A = np.zeros((2*n, 2*n)); rhs = np.zeros(2*n)
        A[:n, :n] = Lf; A[n:, n:] = La
        idx = lambda i, j: i*Nz + j
        bot = [idx(i, 0) for i in range(Nr)]; topf = [idx(i, Nz-1) for i in range(Nr)]
        ifa = [idx(i, 0) for i in range(Nr)]; topa = [idx(i, Nz-1) for i in range(Nr)]
        K, P = self.k, self.P
        # bottom z=-d (fluid / vacuum below): mu dz phi1' - DtN_below(phi1') = (mu-1) Haz
        Vb = np.zeros((Nr, n)); Vb[np.arange(Nr), bot] = 1
        Hbr, Hbz = self.Ha(self.r, -d*np.ones(Nr))
        rows = np.zeros((Nr, 2*n))
        rows[:, :n] = P@(mu*dzf[bot, :]) - (K[:, None]*(P@Vb))
        A[bot, :] = rows; rhs[bot] = P@((mu-1)*Hbz)
        # top: DtN above, mode 0 -> Dirichlet gauge
        Vt = np.zeros((Nr, n)); Vt[np.arange(Nr), topa] = 1
        rows = np.zeros((Nr, 2*n))
        rows[:, n:] = P@dza[topa, :] + K[:, None]*(P@Vt)
        rows[0, n:] = P[0]@Vt
        A[[n+t for t in topa], :] = rows; rhs[[n+t for t in topa]] = 0
        # interface: continuity + flux
        rows = np.zeros((Nr, 2*n))
        rows[np.arange(Nr), topf] = 1; rows[np.arange(Nr), [n+t for t in ifa]] = -1
        A[topf, :] = rows; rhs[topf] = 0
        Har, Haz = self.Ha(self.r, h)
        rows = np.zeros((Nr, 2*n))
        rows[:, :n] = mu*(dzf[topf, :] - hp[:, None]*drf[topf, :])
        rows[:, n:] = -(dza[ifa, :] - hp[:, None]*dra[ifa, :])
        A[[n+t for t in ifa], :] = rows; rhs[[n+t for t in ifa]] = (mu-1)*(Haz - hp*Har)
        sol = np.linalg.solve(A, rhs)
        p1 = sol[:n]
        Hz = Haz - dzf[topf, :]@p1
        Hr = Har - drf[topf, :]@p1
        s = np.sqrt(1+hp**2)
        Hn = (Hz - hp*Hr)/s
        return Hr, Hz, Hn

    def iterate(self, h, alpha=1.0, tol=1e-8, maxit=3000, blowup=12.0):
        hist = []
        for it in range(maxit):
            hn = (1-alpha)*h + alpha*self.T(h)
            dh = np.max(np.abs(hn-h)); hist.append(dh); h = hn
            if not np.all(np.isfinite(h)) or np.max(np.abs(h)) > blowup: return h, it+1, False, hist
            if dh < tol: return h, it+1, True, hist
        return h, maxit, False, hist
