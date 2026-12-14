
"""
hexcell.py — doubly periodic (triangular-lattice) cell for the 3D Rosensweig pattern,
deep linear ferrofluid below z=h(x,y), vacuum above, uniform normal field.
Units: l_c = sqrt(sigma/rho g) = 1, energy/area sigma = 1, mu0 = 1. q_c = 1.

Symmetry-reduced collocation: unknown fields are invariant under a point group G (list of
integer 2x2 matrices acting on lattice coordinates); values are kept at one grid point per
G-orbit. Horizontal operators are full-grid spectral operators restricted as R.D.E, built
with the minimal-|G| representative of each aliasing class (ties removed), so that they
commute exactly with G. Vertical: surface-following layers with Chebyshev in zeta, exact
Dirichlet-to-Neumann closures at the outer boundaries (bordered system for the gauge).
"""
import numpy as np

def cheb(N):
    x = np.cos(np.pi*np.arange(N)/(N-1))
    c = np.r_[2, np.ones(N-2), 2]*(-1)**np.arange(N)
    X = np.tile(x, (N, 1)).T
    dX = X - X.T
    Dm = np.outer(c, 1/c)/(dX + np.eye(N))
    Dm -= np.diag(Dm.sum(1))
    return Dm, x

D6_GEN = [np.array([[0, -1], [1, 1]]), np.array([[1, 1], [0, -1]])]   # C6, mirror y->-y (lattice coords, 60deg basis)
C2V = [np.eye(2, dtype=int), -np.eye(2, dtype=int), np.array([[1, 1], [0, -1]]), np.array([[-1, -1], [0, 1]])]

def close_group(gens):
    G = [np.eye(2, dtype=int)]
    changed = True
    while changed:
        changed = False
        for g in list(G):
            for s in gens:
                h = s @ g
                if not any((h == x).all() for x in G):
                    G.append(h); changed = True
    return G

class HexCell:
    def __init__(self, chi, N=30, Nz=14, A=None, ops='D6'):
        self.chi, self.mu = chi, 1+chi
        self.N, self.Nz = N, Nz
        a = 4*np.pi/np.sqrt(3)
        self.A = np.array([[a, a/2], [0, a*np.sqrt(3)/2]]) if A is None else np.array(A, float)
        self.Bv = 2*np.pi*np.linalg.inv(self.A).T          # columns b1, b2
        self.area = abs(np.linalg.det(self.A))
        G = close_group(D6_GEN) if ops == 'D6' else (C2V if ops == 'C2v' else ops)
        self.G = G
        # orbits on grid
        idx = np.arange(N*N).reshape(N, N)
        I, J = np.meshgrid(np.arange(N), np.arange(N), indexing='ij')
        orb = -np.ones((N, N), int); reps = []
        for i in range(N):
            for j in range(N):
                if orb[i, j] >= 0: continue
                o = len(reps); reps.append((i, j))
                for g in G:
                    ii, jj = (g @ np.array([i, j])) % N
                    orb[ii, jj] = o
        self.orb = orb.ravel(); self.reps = reps; self.no = len(reps)
        self.E = np.zeros((N*N, self.no)); self.E[np.arange(N*N), self.orb] = 1.0
        self.rep_idx = np.array([i*N + j for i, j in reps])
        self.w = self.E.sum(0)/(N*N)                       # mean weights
        # spectral: minimal-|G| representative, ties removed
        m = np.fft.fftfreq(N)*N
        M1, M2 = np.meshgrid(m, m, indexing='ij')
        # minimal-|G| representatives; ties (BZ boundary) handled by averaging over the tied set (equivariant)
        cand=[]
        for k1 in (-1, 0, 1):
            for k2 in (-1, 0, 1):
                n1, n2 = M1 + k1*N, M2 + k2*N
                gx = self.Bv[0, 0]*n1 + self.Bv[0, 1]*n2
                gy = self.Bv[1, 0]*n1 + self.Bv[1, 1]*n2
                cand.append((gx, gy, gx**2 + gy**2))
        g2min = np.min([c_[2] for c_ in cand], axis=0)
        cnt = np.zeros((N, N)); Gx = np.zeros((N, N)); Gy = np.zeros((N, N)); Gxx = np.zeros((N, N)); Gyy = np.zeros((N, N)); Gxy = np.zeros((N, N))
        for gx, gy, g2 in cand:
            sel = np.abs(g2 - g2min) <= 1e-9*(1+g2min)
            cnt += sel; Gx += sel*gx; Gy += sel*gy; Gxx += sel*gx*gx; Gyy += sel*gy*gy; Gxy += sel*gx*gy
        Gx /= cnt; Gy /= cnt; Gxx /= cnt; Gyy /= cnt; Gxy /= cnt
        mask = np.ones((N, N))
        self.ntie = int((cnt > 1).sum())
        self.mask = mask; self.Gmag = np.sqrt(g2min)
        def op(mult):
            Id = np.eye(N*N).reshape(N*N, N, N)
            F = np.fft.fft2(Id, axes=(1, 2))
            out = np.real(np.fft.ifft2(F*mult[None], axes=(1, 2))).reshape(N*N, N*N).T
            return out          # full-grid operator: (out @ f)
        self.full = {}
        for name, mult in [('x', 1j*Gx), ('y', 1j*Gy), ('xx', -Gxx), ('yy', -Gyy),
                           ('xy', -Gxy), ('K', self.Gmag), ('F', mask)]:
            self.full[name] = op(mult)
        self.H = {k: v[self.rep_idx] @ self.E for k, v in self.full.items()}   # reduced (no x no)
        Dc, x = cheb(Nz); self.zeta = (1-x)/2; self.Dz = -2*Dc; self.Dzz = self.Dz @ self.Dz
        self.Hc = np.sqrt(2*(self.mu+1)/self.mu)/(self.mu-1)
        # grid coordinates of reps
        self.xy = np.array([self.A @ np.array([i/N, j/N]) for i, j in reps])

    # ---------- helpers
    def mean(self, f): return self.w @ f
    def filt(self, h): return self.H['F'] @ h
    def d(self, f, k): return self.H[k] @ f

    def layer(self, z0x, z0y, z0xx, z0yy, w, wx, wy, wxx, wyy):
        no, Nz = self.no, self.Nz
        zt = self.zeta[None, :]
        Sx = (z0x[:, None] + zt*wx[:, None])/w[:, None]
        Sy = (z0y[:, None] + zt*wy[:, None])/w[:, None]
        cz = -((z0xx+z0yy)[:, None] + zt*(wxx+wyy)[:, None])/w[:, None] + 2*(Sx*wx[:, None] + Sy*wy[:, None])/w[:, None]
        czz = Sx**2 + Sy**2 + 1/w[:, None]**2
        L = np.zeros((no, Nz, no, Nz))
        lap = self.H['xx'] + self.H['yy']
        for a in range(Nz): L[:, a, :, a] += lap
        L -= 2*(Sx[:, :, None, None]*self.H['x'][:, None, :, None] + Sy[:, :, None, None]*self.H['y'][:, None, :, None])*self.Dz[None, :, None, :]
        ii = np.arange(no)
        L[ii, :, ii, :] += czz[:, :, None]*self.Dzz[None] + cz[:, :, None]*self.Dz[None]
        return L, Sx, Sy, w

    def magnetics(self, h, H1=None):
        chi, mu, no, Nz = self.chi, self.mu, self.no, self.Nz
        H1 = self.Hc if H1 is None else H1
        M = chi*H1
        hx, hy, hxx, hyy = (self.d(h, k) for k in ('x', 'y', 'xx', 'yy'))
        D = 2.0 + max(0.0, -h.min()); Ztop = max(0.0, h.max()) + 2.0
        Z = 0*h
        Lf, Sxf, Syf, wf = self.layer(Z, Z, Z, Z, h + D, hx, hy, hxx, hyy)
        La, Sxa, Sya, wa = self.layer(hx, hy, hxx, hyy, Ztop - h, -hx, -hy, -hxx, -hyy)
        n = no*Nz
        Asys = np.zeros((2*n+1, 2*n+1)); rhs = np.zeros(2*n+1)
        Asys[:n, :n] = Lf.reshape(n, n); Asys[n:2*n, n:2*n] = La.reshape(n, n)
        def rows(layer_offset, a): return layer_offset + np.arange(no)*Nz + a
        def dz_rows(Sx, Sy, w, a):   # operators at level a acting on that layer: d/dz, d/dx|z, d/dy|z  (no x n)
            Dzr = np.zeros((no, no, Nz)); Dxr = np.zeros((no, no, Nz)); Dyr = np.zeros((no, no, Nz))
            ii = np.arange(no)
            Dzr[ii, ii, :] = self.Dz[a][None, :]/w[:, None]
            Dxr[:, :, a] += self.H['x']; Dyr[:, :, a] += self.H['y']
            Dxr[ii, ii, :] -= (Sx[:, a]/w)[:, None]*self.Dz[a][None, :]*w[:, None]   # S * dzeta  (Dz[a]/w*w)
            Dyr[ii, ii, :] -= (Sy[:, a]/w)[:, None]*self.Dz[a][None, :]*w[:, None]
            return Dzr.reshape(no, n), Dxr.reshape(no, n), Dyr.reshape(no, n)
        K = self.H['K']
        # fluid bottom (a=0): d/dz phi - K phi = 0 ; bordered gauge column
        Dzb, _, _ = dz_rows(Sxf, Syf, wf, 0)
        Vb = np.zeros((no, n)); Vb[np.arange(no), np.arange(no)*Nz + 0] = 1
        rb = rows(0, 0); Asys[rb, :] = 0; Asys[rb, :n] = Dzb - K @ Vb; Asys[rb, 2*n] = 1.0
        Asys[2*n, rb] = self.w            # gauge: mean of phi1 at bottom = 0
        # vacuum top (a=Nz-1): d/dz phi + K phi = 0
        Dzt, _, _ = dz_rows(Sxa, Sya, wa, Nz-1)
        Vt = np.zeros((no, n)); Vt[np.arange(no), np.arange(no)*Nz + Nz-1] = 1
        rt = rows(n, Nz-1); Asys[rt, :] = 0; Asys[rt, n:2*n] = Dzt + K @ Vt
        # interface: fluid a=Nz-1 (continuity), vacuum a=0 (flux)
        rf = rows(0, Nz-1); Asys[rf, :] = 0
        Asys[rf, np.arange(no)*Nz + Nz-1] = 1; Asys[rf, n + np.arange(no)*Nz] = -1; rhs[rf] = -M*h
        Dzf, Dxf, Dyf = dz_rows(Sxf, Syf, wf, Nz-1)
        Dza, Dxa, Dya = dz_rows(Sxa, Sya, wa, 0)
        ra = rows(n, 0); Asys[ra, :] = 0
        Asys[ra, :n] = mu*(Dzf - hx[:, None]*Dxf - hy[:, None]*Dyf)
        Asys[ra, n:2*n] = -(Dza - hx[:, None]*Dxa - hy[:, None]*Dya)
        sol = np.linalg.solve(Asys, rhs)
        p1 = sol[:n]; self.lastlam = sol[2*n]
        Hz = H1 - Dzf @ p1; Hx = -Dxf @ p1; Hy = -Dyf @ p1
        s = np.sqrt(1 + hx**2 + hy**2)
        Hn = (Hz - hx*Hx - hy*Hy)/s
        return Hx, Hy, Hz, Hn

    def pressure(self, h, H1=None):
        Hx, Hy, Hz, Hn = self.magnetics(h, H1)
        c = self.chi
        return 0.5*c*(Hx**2 + Hy**2 + Hz**2) + 0.5*c**2*Hn**2

    def curvature(self, h, jac=False):
        hx, hy, hxx, hyy, hxy = (self.d(h, k) for k in ('x', 'y', 'xx', 'yy', 'xy'))
        s2 = 1 + hx**2 + hy**2; s = np.sqrt(s2)
        Nn = (1+hy**2)*hxx - 2*hx*hy*hxy + (1+hx**2)*hyy
        kap = -Nn/s**3
        if not jac: return kap
        H = self.H
        dN = ((1+hy**2)[:, None]*H['xx'] + (2*hy*hxx - 2*hx*hxy)[:, None]*H['y'] - (2*hy*hxy - 2*hx*hyy)[:, None]*H['x']
              - (2*hx*hy)[:, None]*H['xy'] + (1+hx**2)[:, None]*H['yy'])
        J = -(dN/s[:, None]**3 - (3*Nn/s**5)[:, None]*(hx[:, None]*H['x'] + hy[:, None]*H['y']))
        return kap, J

    def shape(self, Pm, h0, tol=1e-11, maxit=40):
        no = self.no
        h = h0.copy(); C = -self.mean(Pm)
        for _ in range(maxit):
            kap, Jk = self.curvature(h, jac=True)
            R = kap + h - Pm - C
            J = np.zeros((no+1, no+1)); J[:no, :no] = Jk + np.eye(no); J[:no, no] = -1; J[no, :no] = self.w
            dd = np.linalg.solve(J, -np.r_[R, self.mean(h)])
            h += dd[:no]; C += dd[no]
            if np.max(np.abs(dd[:no])) < tol: break
        return h

    def T(self, h, H1=None):
        h = self.filt(h)
        return self.filt(self.shape(self.pressure(h, H1), h))

    def iterate(self, h, H1=None, alpha=1.0, tol=1e-9, maxit=500, verbose=False):
        for it in range(maxit):
            hn = (1-alpha)*h + alpha*self.T(h, H1)
            dd = np.max(np.abs(hn-h)); h = hn
            if verbose and it % 10 == 0: print(it, dd, h.max(), flush=True)
            if not np.all(np.isfinite(h)) or np.max(np.abs(h)) > 12: return h, it+1, False
            if dd < tol: return h, it+1, True
        return h, maxit, False

    def anderson(self, h, H1=None, m=6, beta=1.0, tol=1e-10, maxit=200, verbose=False):
        X=[]; Fs=[]
        for it in range(maxit):
            g = self.T(h, H1); f = g - h
            res = np.max(np.abs(f))
            if verbose and it % 5 == 0: print(it, res, h[0], flush=True)
            if not np.all(np.isfinite(g)): return h, it, False
            if res < tol: return g, it+1, True
            X.append(h.copy()); Fs.append(f.copy())
            if len(X) > m: X.pop(0); Fs.pop(0)
            if len(X) == 1:
                h = h + beta*f
            else:
                dF = np.array([Fs[i+1]-Fs[i] for i in range(len(Fs)-1)]).T
                dX = np.array([X[i+1]-X[i] for i in range(len(X)-1)]).T
                gam = np.linalg.lstsq(dF, f, rcond=None)[0]
                h = h + beta*f - (dX + beta*dF) @ gam
        return h, maxit, False

    def energy(self, h, H1=None, nq=12):
        X, W = np.polynomial.legendre.leggauss(nq); T = 0.5*(X+1); W = 0.5*W
        f = 0.0
        for t, w in zip(T, W):
            ht = t*h
            f += w*self.mean((self.curvature(ht) + ht - self.pressure(ht, H1))*h)
        return f

    def star(self, gvec_list):
        """sum of cos(G.x) over given reciprocal vectors, evaluated at reps"""
        return sum(np.cos(self.xy @ np.asarray(g, float)) for g in gvec_list)
