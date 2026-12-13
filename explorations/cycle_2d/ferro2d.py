"""
ferro2d.py — 2D (x,z) toy model of a ferrofluid free surface in a (possibly
non-uniform) applied field, solved by the self-consistent cycle

    field -> shape -> magnetisation -> field -> ...

Units (dimensionless): capillary length l_c = sqrt(sigma/(rho g)) = 1,
pressure unit sqrt(rho g sigma) = 1, mu_0 = 1.  Then sigma = rho g = 1,
q_c = 1, lambda_c = 2 pi, and   M_c^2 = 2 (1 + 1/mu_r).

Geometry: deep fluid (linear, chi) below z = h(x), vacuum above,
periodic in x with period L.

Magnetostatics (given shape): bound surface charge q = M.n on the interface,
    q = 2*Lam * ( Ha.n + PV[ H_q.n ] ),   Lam = chi/(2+chi),
discretised by a Nystrom method with the periodic 2D kernel
    (Hx - i Hz)(w) = q ds / (2L) * cot(pi w / L)
and singularity subtraction (periodic Hilbert transform), spectrally accurate.

Shape (given magnetic pressure P_m):
    sigma*kappa + rho g h - P_m = C,   <h> = 0 (volume),
    P_m = mu0 Mbar H + mu0 Mn^2/2 = chi H^2/2 + chi^2 Hn^2/2  (fluid side).
Solved by Newton (exact nonlinear curvature).

Outer cycle:  h <- (1-alpha) h + alpha * T[h],  T = shape(P_m[h]).
"""
import numpy as np

# ---------------------------------------------------------------- spectral
def wavenumbers(N, L):
    return 2*np.pi*np.fft.fftfreq(N, d=L/N)

def dx(f, L, order=1):
    k = wavenumbers(len(f), L)
    fk = np.fft.fft(f)
    if order % 2 == 1:
        fk[len(f)//2] = 0.0
    return np.real(np.fft.ifft((1j*k)**order * fk))

def diff_matrix(N, L):
    k = wavenumbers(N, L); k[N//2] = 0.0
    I = np.eye(N)
    return np.real(np.fft.ifft(1j*k[:, None]*np.fft.fft(I, axis=0), axis=0))

def hilbert_matrix(N):
    m = np.fft.fftfreq(N)*N
    s = -1j*np.sign(m); s[N//2] = 0.0
    I = np.eye(N)
    return np.real(np.fft.ifft(s[:, None]*np.fft.fft(I, axis=0), axis=0))


class Ferro2D:
    def __init__(self, N, L, chi, Ha_func):
        """Ha_func(x, z) -> (Hx, Hz): applied (vacuum, source-free near surface) field."""
        self.N, self.L, self.chi = N, L, chi
        self.Lam = chi/(2.0+chi)
        self.x = np.arange(N)*L/N
        self.D = diff_matrix(N, L)
        self.Hil = hilbert_matrix(N)
        self.Ha_func = Ha_func
        self.n_bem = 0

    # ------------------------------------------------------------ BEM
    def magnetics(self, h):
        N, L, x = self.N, self.L, self.x
        hp, hpp = dx(h, L, 1), dx(h, L, 2)
        zeta = x + 1j*h
        zp = 1 + 1j*hp
        zpp = 1j*hpp
        J = np.abs(zp)
        tau = zp/J                    # t_x + i t_z
        nu = 1j*tau                   # n_x + i n_z  (n points into vacuum)
        w = L/N
        dzeta = zeta[:, None] - zeta[None, :]
        dxx = x[:, None] - x[None, :]
        with np.errstate(divide='ignore', invalid='ignore'):
            S = (1/np.tan(np.pi*dzeta/L) - 1/np.tan(np.pi*dxx/L)/zp[:, None])/(2*L)
        S[np.diag_indices(N)] = zpp/(4*np.pi*zp**2)
        A = S*w*J[None, :] + self.Hil*J[None, :]/(2*zp[:, None])
        Kn = np.real(nu[:, None]*A)
        Kt = np.real(tau[:, None]*A)
        Hax, Haz = self.Ha_func(x, h)
        Han = Hax*nu.real + Haz*nu.imag
        Hat = Hax*tau.real + Haz*tau.imag
        q = np.linalg.solve(np.eye(N) - 2*self.Lam*Kn, 2*self.Lam*Han)
        Hn = Han + Kn@q - q/2          # fluid side
        Ht = Hat + Kt@q
        self.n_bem += 1
        return Hn, Ht, q

    def pressure(self, h):
        Hn, Ht, _ = self.magnetics(h)
        c = self.chi
        return 0.5*c*(Hn**2 + Ht**2) + 0.5*c**2*Hn**2

    # ------------------------------------------------------------ shape step
    def shape(self, P, h0, tol=1e-12, maxit=50):
        N, D = self.N, self.D
        h = h0.copy(); C = -P.mean()
        for _ in range(maxit):
            hp = D@h
            g = hp/np.sqrt(1+hp**2)
            R = -D@g + h - P - C
            Jm = np.zeros((N+1, N+1))
            Jm[:N, :N] = -D@(((1+hp**2)**-1.5)[:, None]*D) + np.eye(N)
            Jm[:N, N] = -1.0
            Jm[N, :N] = 1.0/N
            rhs = -np.concatenate([R, [h.mean()]])
            d = np.linalg.solve(Jm, rhs)
            h += d[:N]; C += d[N]
            if np.max(np.abs(d[:N])) < tol:
                break
        return h

    def T(self, h):
        # the Nyquist mode is invisible to the spectral curvature operator but
        # not to the BEM kernel -> spurious lambda >> 1; project it out.
        h = nyq_free(h)
        return nyq_free(self.shape(self.pressure(h), h))

    # ------------------------------------------------------------ cycle
    def iterate(self, h, alpha=1.0, tol=1e-10, maxit=5000, sym=None,
                record=False, blowup=10.0):
        hist = []
        for n in range(maxit):
            hn = (1-alpha)*h + alpha*self.T(h)
            if sym == 'even':
                hn = 0.5*(hn + np.roll(hn[::-1], 1))
            dh = np.max(np.abs(hn-h))
            if record:
                hist.append((np.max(np.abs(hn)), dh, hn.copy() if record == 'full' else None))
            h = hn
            if not np.all(np.isfinite(h)) or np.max(np.abs(h)) > blowup:
                return h, n+1, False, hist
            if dh < tol:
                return h, n+1, True, hist
        return h, maxit, False, hist

    # ------------------------------------------------------------ Jacobian of T
    def jacobian_T(self, h, eps=1e-6):
        N = self.N
        T0 = self.T(h)
        Jm = np.zeros((N, N))
        for j in range(N):
            e = np.zeros(N); e[j] = eps
            Jm[:, j] = (self.T(h+e) - self.T(h-e))/(2*eps)
        return Jm, T0


# ---------------------------------------------------------------- helpers
def nyq_free(h):
    hk = np.fft.fft(h); hk[len(h)//2] = 0.0
    return np.real(np.fft.ifft(hk))

def uniform_normal(Hfluid, chi):
    """Applied vacuum field Ha such that the flat-surface fluid-side field is Hfluid (normal)."""
    Ha = Hfluid*(2+chi)/2
    return lambda x, z: (np.zeros_like(x), Ha*np.ones_like(x))

def uniform_tangential(H0):
    return lambda x, z: (H0*np.ones_like(x), np.zeros_like(x))

def Mc(chi):
    mur = 1+chi
    return np.sqrt(2*(1+1/mur))

def G_normal(q, M, chi):
    return M**2*q/(1+1/(1+chi))

def G_tangential(q, H0, chi):
    return -chi**2*H0**2*q/(2+chi)

def K(q):
    return 1 + q**2
