"""Bloch phonon problem around the nonlinear hexagonal state (companion of hexcell.py).

Linearized Hamiltonian surface dynamics (Zakharov variables, deep layer):
    d(dh)/dt = G(h0) dpsi,   d(dpsi)/dt = -K dh,   K = d/dh [kappa + h - P_m](h0)
so omega^2 dh = G_q K_q dh in the Bloch sector dh = exp(i q.x) u(x), u cell-periodic.
K is the Hessian of the energy (the static residual is its exact variation), G the
hydrodynamic Dirichlet-Neumann operator of the fluid below h0.

Both are obtained by exact linearization of the hexcell discretization: base (cell-periodic)
fields keep the minimal-|G| spectral operators H, perturbation (Bloch-envelope) fields use the
shifted operators Hq built with multipliers G+q (minimal |G+q| representative, ties averaged).
Units: rho = g = sigma = 1 (l_c = 1, time sqrt(l_c/g)), mu0 = 1.
"""
import numpy as np

from .hexcell import HexCell, cheb

try:                                     # in-place factorization: no copy of the dense system
    from scipy.linalg import lu_factor, lu_solve

    def _solve(A, B):
        """Solve A X = B, factorizing A.T (Fortran-ordered view of the C-ordered A) in place."""
        lu = lu_factor(A.T, overwrite_a=True, check_finite=False)
        return lu_solve(lu, B, trans=1, check_finite=False)
except ImportError:                      # pragma: no cover
    _solve = np.linalg.solve

ID2 = [np.eye(2, dtype=int)]


def shifted_ops(cell, q):
    """Full-grid spectral operators acting on Bloch envelopes u (f = exp(iq.x) u)."""
    N = cell.N
    q = np.asarray(q, float)
    m = np.fft.fftfreq(N)*N
    M1, M2 = np.meshgrid(m, m, indexing='ij')
    cand = []
    for k1 in (-1, 0, 1):
        for k2 in (-1, 0, 1):
            n1, n2 = M1 + k1*N, M2 + k2*N
            gx = cell.Bv[0, 0]*n1 + cell.Bv[0, 1]*n2 + q[0]
            gy = cell.Bv[1, 0]*n1 + cell.Bv[1, 1]*n2 + q[1]
            cand.append((gx, gy, gx**2 + gy**2))
    g2min = np.min([c[2] for c in cand], axis=0)
    cnt = np.zeros((N, N)); acc = {k: np.zeros((N, N)) for k in ('x', 'y', 'xx', 'yy', 'xy')}
    for gx, gy, g2 in cand:
        sel = np.abs(g2 - g2min) <= 1e-9*(1 + g2min)
        cnt += sel
        for k, v in (('x', gx), ('y', gy), ('xx', gx*gx), ('yy', gy*gy), ('xy', gx*gy)):
            acc[k] += sel*v
    for k in acc:
        acc[k] /= cnt
    mult = {'x': 1j*acc['x'], 'y': 1j*acc['y'], 'xx': -acc['xx'], 'yy': -acc['yy'], 'xy': -acc['xy'],
            'K': np.sqrt(g2min)}
    F = np.fft.fft2(np.eye(N*N).reshape(N*N, N, N), axes=(1, 2))
    return {k: np.fft.ifft2(F*v[None], axes=(1, 2)).reshape(N*N, N*N).T for k, v in mult.items()}


def full_cell(chi, N, Nz, A):
    return HexCell(chi, N=N, Nz=Nz, A=A, ops=ID2)


class BlochProblem:
    """Linearization of the full-grid hexcell problem about an equilibrium h0 (full grid)."""

    def __init__(self, cell, h0, H1=None):
        assert cell.no == cell.N**2, "use a full-grid cell (ops = identity)"
        self.c, self.h = cell, np.asarray(h0, float)
        self.H1 = cell.Hc if H1 is None else H1
        self.M = cell.chi*self.H1
        H = cell.H
        h = self.h
        self.hx, self.hy, self.hxx, self.hyy, self.hxy = (H[k] @ h for k in ('x', 'y', 'xx', 'yy', 'xy'))
        self.D = 2.0 + max(0.0, -h.min()); self.Ztop = max(0.0, h.max()) + 2.0
        z = 0*h
        # layer geometry: (z0x, z0y, z0xx, z0yy, w, wx, wy, wxx, wyy) and its derivative wrt h (signs)
        self.geo = {'f': (z, z, z, z, h + self.D, self.hx, self.hy, self.hxx, self.hyy),
                    'a': (self.hx, self.hy, self.hxx, self.hyy, self.Ztop - h, -self.hx, -self.hy, -self.hxx, -self.hyy)}
        self.dgeo = {'f': (0, 0, 0, 0, 1, 1, 1, 1, 1), 'a': (1, 1, 1, 1, -1, -1, -1, -1, -1)}
        self.coef = {k: self._coef(*v) for k, v in self.geo.items()}
        self._base_solve()

    # ---------------------------------------------------------------- geometry
    def _coef(self, z0x, z0y, z0xx, z0yy, w, wx, wy, wxx, wyy):
        zt = self.c.zeta[None, :]
        Sx = (z0x[:, None] + zt*wx[:, None])/w[:, None]
        Sy = (z0y[:, None] + zt*wy[:, None])/w[:, None]
        cz = -((z0xx + z0yy)[:, None] + zt*(wxx + wyy)[:, None])/w[:, None] + 2*(Sx*wx[:, None] + Sy*wy[:, None])/w[:, None]
        czz = Sx**2 + Sy**2 + 1/w[:, None]**2
        return Sx, Sy, cz, czz

    def _dcoef(self, lay, d):
        """Perturbations of layer coefficients for dh -> columns; d = dict of dh, dhx, ... (no x ncol)."""
        z0x, z0y, z0xx, z0yy, w, wx, wy, wxx, wyy = self.geo[lay]
        s = self.dgeo[lay]
        dz0x, dz0y, dz0xx, dz0yy = (s[0]*d['x'], s[1]*d['y'], s[2]*d['xx'], s[3]*d['yy'])
        dw, dwx, dwy, dwxx, dwyy = (s[4]*d['h'], s[5]*d['x'], s[6]*d['y'], s[7]*d['xx'], s[8]*d['yy'])
        Sx, Sy, cz, czz = self.coef[lay]
        zt = self.c.zeta[None, :, None]
        W = w[:, None, None]
        dSx = (dz0x[:, None, :] + zt*dwx[:, None, :])/W - Sx[:, :, None]*dw[:, None, :]/W
        dSy = (dz0y[:, None, :] + zt*dwy[:, None, :])/W - Sy[:, :, None]*dw[:, None, :]/W
        num = (z0xx + z0yy)[:, None] + self.c.zeta[None, :]*(wxx + wyy)[:, None]
        sw = Sx*wx[:, None] + Sy*wy[:, None]
        dcz = (-((dz0xx + dz0yy)[:, None, :] + zt*(dwxx + dwyy)[:, None, :])/W + num[:, :, None]*dw[:, None, :]/W**2
               + 2*(dSx*wx[:, None, None] + Sx[:, :, None]*dwx[:, None, :] + dSy*wy[:, None, None] + Sy[:, :, None]*dwy[:, None, :])/W
               - 2*sw[:, :, None]*dw[:, None, :]/W**2)
        dczz = 2*Sx[:, :, None]*dSx + 2*Sy[:, :, None]*dSy - 2*dw[:, None, :]/W**3
        return dSx, dSy, dcz, dczz

    # ---------------------------------------------------------------- assembly
    def _layer_into(self, A, off, lay, Hop):
        """Write the layer Laplacian rows into A[off:off+n, off:off+n], one zeta level at a time
        (avoids the (no, Nz, no, Nz) temporaries)."""
        c = self.c; no, Nz = c.no, c.Nz; n = no*Nz
        Sx, Sy, cz, czz = self.coef[lay]
        lap = Hop['xx'] + Hop['yy']
        ii = np.arange(no)
        for a in range(Nz):
            blk = np.zeros((no, no, Nz), A.dtype)
            blk[:, :, a] += lap
            blk -= 2*(Sx[:, a, None, None]*Hop['x'][:, :, None] + Sy[:, a, None, None]*Hop['y'][:, :, None])*c.Dz[a][None, None, :]
            blk[ii, ii, :] += czz[:, a, None]*c.Dzz[a][None, :] + cz[:, a, None]*c.Dz[a][None, :]
            A[off + ii*Nz + a, off:off + n] = blk.reshape(no, n)

    def _ncoef(self, lay, lev):
        """c_z = 1/w + hx Sx + hy Sy at a level (normal-flux operator c_z Dz - hx Hx - hy Hy)."""
        Sx, Sy, _, _ = self.coef[lay]
        w = self.geo[lay][4]
        return 1/w + self.hx*Sx[:, lev] + self.hy*Sy[:, lev]

    def _row(self, coeffz, lev, Hop, hxc, hyc, dtype):
        """Rows (no x n) of  coeffz*Dz[lev].phi - hxc*Hx phi_lev - hyc*Hy phi_lev  on one layer."""
        c = self.c; no, Nz = c.no, c.Nz
        R = np.zeros((no, no, Nz), dtype)
        ii = np.arange(no)
        R[ii, ii, :] = coeffz[:, None]*c.Dz[lev][None, :]
        R[:, :, lev] -= hxc[:, None]*Hop['x'] + hyc[:, None]*Hop['y']
        return R.reshape(no, no*Nz)

    def assemble(self, Hop, bordered, dtype):
        c = self.c; no, Nz = c.no, c.Nz; n = no*Nz
        m = 2*n + (1 if bordered else 0)
        A = np.zeros((m, m), dtype)
        self._layer_into(A, 0, 'f', Hop)
        self._layer_into(A, n, 'a', Hop)
        rows = lambda off, lev: off + np.arange(no)*Nz + lev
        wf, wa = self.geo['f'][4], self.geo['a'][4]
        z = 0*self.h
        rb = rows(0, 0); A[rb, :] = 0
        A[rb, :n] = self._row(1/wf, 0, Hop, z, z, dtype); A[np.ix_(rb, rows(0, 0))] -= Hop['K']
        if bordered:
            A[rb, 2*n] = 1.0; A[2*n, rb] = c.w
        rt = rows(n, Nz-1); A[rt, :] = 0
        A[rt, n:2*n] = self._row(1/wa, Nz-1, Hop, z, z, dtype); A[np.ix_(rt, rows(n, Nz-1))] += Hop['K']
        rf = rows(0, Nz-1); A[rf, :] = 0
        A[rf, rows(0, Nz-1)] = 1.0; A[rf, rows(n, 0)] = -1.0
        ra = rows(n, 0); A[ra, :] = 0
        A[ra, :n] = c.mu*self._row(self._ncoef('f', Nz-1), Nz-1, Hop, self.hx, self.hy, dtype)
        A[ra, n:2*n] = -self._row(self._ncoef('a', 0), 0, Hop, self.hx, self.hy, dtype)
        return A

    def _base_solve(self):
        c = self.c; no, Nz = c.no, c.Nz; n = no*Nz
        A = self.assemble(c.H, True, float)
        rhs = np.zeros(2*n + 1); rhs[np.arange(no)*Nz + Nz-1] = -self.M*self.h
        sol = np.linalg.solve(A, rhs)
        self.pf, self.pa = sol[:n].reshape(no, Nz), sol[n:2*n].reshape(no, Nz)
        Dz, H = c.Dz, c.H
        top = Nz-1
        Sxf, Syf, _, _ = self.coef['f']
        wf = self.geo['f'][4]
        dzf = self.pf @ Dz.T
        self.Hz = self.H1 - dzf[:, top]/wf
        self.Hx = -(H['x'] @ self.pf[:, top] - Sxf[:, top]*dzf[:, top])
        self.Hy = -(H['y'] @ self.pf[:, top] - Syf[:, top]*dzf[:, top])
        self.s = np.sqrt(1 + self.hx**2 + self.hy**2)
        self.Hn = (self.Hz - self.hx*self.Hx - self.hy*self.Hy)/self.s

    # ---------------------------------------------------------------- linearization
    def _L1phi(self, lay, phi, dc):
        """(perturbed layer operator) applied to the base potential: (no, Nz, ncol)."""
        H, Dz, Dzz = self.c.H, self.c.Dz, self.c.Dzz
        dSx, dSy, dcz, dczz = dc
        gx = (H['x'] @ phi) @ Dz.T; gy = (H['y'] @ phi) @ Dz.T
        return (-2*(dSx*gx[:, :, None] + dSy*gy[:, :, None]) + dczz*(phi @ Dzz.T)[:, :, None]
                + dcz*(phi @ Dz.T)[:, :, None])

    def hessian(self, q):
        """K_q = d/dh [kappa + h - P_m] in the Bloch sector q (no x no, complex)."""
        c = self.c; no, Nz = c.no, c.Nz; n = no*Nz; top = Nz-1
        q = np.asarray(q, float)
        bordered = np.allclose(q, 0)
        Hq = c.H if bordered else shifted_ops(c, q)
        dtype = float if bordered else complex
        I = np.eye(no)
        d = {'h': I, 'x': Hq['x'], 'y': Hq['y'], 'xx': Hq['xx'], 'yy': Hq['yy']}
        dcf, dca = self._dcoef('f', d), self._dcoef('a', d)
        A = self.assemble(Hq, bordered, dtype)
        m = A.shape[0]
        R = np.zeros((m, no), dtype)
        R[:n] = -self._L1phi('f', self.pf, dcf).reshape(n, no)
        R[n:2*n] = -self._L1phi('a', self.pa, dca).reshape(n, no)
        rows = lambda off, lev: off + np.arange(no)*Nz + lev
        Dz, H = c.Dz, c.H
        wf, wa = self.geo['f'][4], self.geo['a'][4]
        dzf, dza = self.pf @ Dz.T, self.pa @ Dz.T
        # bottom / top DtN rows (only w varies there)
        R[rows(0, 0)] = (dzf[:, 0]/wf**2)[:, None]*d['h']
        R[rows(n, top)] = (dza[:, top]/wa**2)[:, None]*(-d['h'])
        if bordered:
            R[2*n] = 0
        # continuity
        R[rows(0, top)] = -self.M*d['h']
        # flux: mu[dcz_f Dz pf - dhx Hx pf - dhy Hy pf]_top - [..]_vac,0
        def dnc(lay, lev, dc):
            Sx, Sy, _, _ = self.coef[lay]
            w = self.geo[lay][4]; sw = self.dgeo[lay][4]
            return (-sw*d['h']/w[:, None]**2 + d['x']*Sx[:, lev][:, None] + self.hx[:, None]*dc[0][:, lev, :]
                    + d['y']*Sy[:, lev][:, None] + self.hy[:, None]*dc[1][:, lev, :])
        tf = dnc('f', top, dcf)*dzf[:, top][:, None] - d['x']*(H['x'] @ self.pf[:, top])[:, None] - d['y']*(H['y'] @ self.pf[:, top])[:, None]
        ta = dnc('a', 0, dca)*dza[:, 0][:, None] - d['x']*(H['x'] @ self.pa[:, 0])[:, None] - d['y']*(H['y'] @ self.pa[:, 0])[:, None]
        R[rows(n, 0)] = -(c.mu*tf - ta)
        X = _solve(A, R); del A
        pf1 = X[:n].reshape(no, Nz, no)
        dz1 = np.einsum('b,abc->ac', Dz[top], pf1)
        p1t = pf1[:, top, :]
        Sxf, Syf, _, _ = self.coef['f']
        dHz = -dz1/wf[:, None] + (dzf[:, top]/wf**2)[:, None]*d['h']
        dHx = -Hq['x'] @ p1t + Sxf[:, top][:, None]*dz1 + dcf[0][:, top, :]*dzf[:, top][:, None]
        dHy = -Hq['y'] @ p1t + Syf[:, top][:, None]*dz1 + dcf[1][:, top, :]*dzf[:, top][:, None]
        ds = (self.hx[:, None]*d['x'] + self.hy[:, None]*d['y'])/self.s[:, None]
        dHn = ((dHz - d['x']*self.Hx[:, None] - self.hx[:, None]*dHx - d['y']*self.Hy[:, None] - self.hy[:, None]*dHy)/self.s[:, None]
               - (self.Hn/self.s)[:, None]*ds)
        chi = c.chi
        dP = chi*(self.Hx[:, None]*dHx + self.Hy[:, None]*dHy + self.Hz[:, None]*dHz) + chi**2*self.Hn[:, None]*dHn
        return self.curv_jac(Hq) + I - dP

    def curv_jac(self, Hq):
        hx, hy, hxx, hyy, hxy = self.hx, self.hy, self.hxx, self.hyy, self.hxy
        s = self.s
        Nn = (1 + hy**2)*hxx - 2*hx*hy*hxy + (1 + hx**2)*hyy
        dN = ((1 + hy**2)[:, None]*Hq['xx'] + (2*hy*hxx - 2*hx*hxy)[:, None]*Hq['y'] - (2*hy*hxy - 2*hx*hyy)[:, None]*Hq['x']
              - (2*hx*hy)[:, None]*Hq['xy'] + (1 + hx**2)[:, None]*Hq['yy'])
        return -(dN/s[:, None]**3 - (3*Nn/s**5)[:, None]*(hx[:, None]*Hq['x'] + hy[:, None]*Hq['y']))

    def dtn(self, q):
        """Hydrodynamic Dirichlet-Neumann operator G_q of the fluid below h0 (no x no)."""
        c = self.c; no, Nz = c.no, c.Nz; n = no*Nz; top = Nz-1
        q = np.asarray(q, float)
        Hq = c.H if np.allclose(q, 0) else shifted_ops(c, q)
        dtype = float if np.allclose(q, 0) else complex
        A = np.zeros((n, n), dtype)
        self._layer_into(A, 0, 'f', Hq)
        rows = lambda lev: np.arange(no)*Nz + lev
        z = 0*self.h
        wf = self.geo['f'][4]
        A[rows(0)] = self._row(1/wf, 0, Hq, z, z, dtype)
        A[np.ix_(rows(0), rows(0))] -= Hq['K']
        A[rows(top)] = 0; A[rows(top), rows(top)] = 1.0
        R = np.zeros((n, no), dtype); R[rows(top)] = np.eye(no)
        phi = _solve(A, R)
        return self._row(self._ncoef('f', top), top, Hq, self.hx, self.hy, dtype) @ phi


def omega2(K, G, mean_free=False, w=None):
    """Eigenvalues omega^2 of G K (symmetrized); mean_free removes the volume mode at q = 0."""
    Ks = 0.5*(K + K.conj().T); Gs = 0.5*(G + G.conj().T)
    g, V = np.linalg.eigh(Gs)
    keep = g > 1e-10*np.abs(g).max()
    S = V[:, keep]*np.sqrt(g[keep])
    Mt = S.conj().T @ Ks @ S
    lam, U = np.linalg.eigh(0.5*(Mt + Mt.conj().T))
    return lam, S @ U
