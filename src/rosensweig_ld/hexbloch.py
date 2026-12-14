"""Bloch phonon problem around the nonlinear hexagonal state (companion of hexcell.py).

Linearized Hamiltonian surface dynamics (Zakharov variables, deep layer):
    d(dh)/dt = G(h0) dpsi,   d(dpsi)/dt = -K dh,   K = d/dh [kappa + h - P_m](h0)
so omega^2 dh = G_q K_q dh in the Bloch sector dh = exp(i q.x) u(x), u cell-periodic.
K is the Hessian of the energy (the static residual is its exact variation), G the
hydrodynamic Dirichlet-Neumann operator of the fluid below h0.

Both are obtained by exact linearization of the hexcell discretization: base (cell-periodic)
fields keep the minimal-|G| spectral operators H, perturbation (Bloch-envelope) fields use the
shifted operators Hq built with multipliers G+q (minimal |G+q| representative, ties averaged).

Symmetry sectors: for a subgroup of the little group of q and a 1D character chi, envelopes obey
u(R_g y) = chi_g exp(i G0_g . R_g y) u(y), G0_g = R_g q - q; only orbit representatives are
unknowns (Sector). The base state is solved D6-reduced. Units: rho = g = sigma = 1, mu0 = 1.
"""
import numpy as np

from .hexcell import HexCell, cheb, close_group, D6_GEN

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


def little_group(cell, q, tol=1e-9):
    """D6 elements g (lattice coordinates) with R_g q = q + G0, G0 reciprocal; returns [(g, G0)]."""
    A = cell.A; Ai = np.linalg.inv(A); Bi = np.linalg.inv(cell.Bv)
    q = np.asarray(q, float)
    out = []
    for g in close_group(D6_GEN):
        R = A @ g @ Ai
        G0 = R @ q - q
        n = Bi @ G0
        if np.allclose(n, np.round(n), atol=1e-7):
            out.append((g, G0))
    return out


def sector_groups(cell, q):
    """Abelian subgroup used for reduction: C2v if the little group has C2, else {E, sigma}; with its 1D characters."""
    A = cell.A; Ai = np.linalg.inv(A)
    lg = little_group(cell, q)
    E = [x for x in lg if np.array_equal(x[0], np.eye(2, dtype=int))][0]
    C2 = [x for x in lg if np.array_equal(x[0], -np.eye(2, dtype=int))]
    mir = [x for x in lg if np.linalg.det(A @ x[0] @ Ai) < 0]
    if not mir:
        return [([E], [1])]
    s = mir[0]
    if C2:
        c2 = C2[0]
        gs = [E, c2, s, (c2[0] @ s[0], None)]
        R4 = A @ gs[3][0] @ Ai
        gs[3] = (gs[3][0], R4 @ np.asarray(q, float) - np.asarray(q, float))
        return [(gs, [1, a, b, a*b]) for a in (1, -1) for b in (1, -1)]
    return [([E, s], [1, b]) for b in (1, -1)]


class Sector:
    """Orbit representatives and reduced operators for one 1D symmetry sector at Bloch vector q."""

    def __init__(self, cell, q, elems=None, chars=None, Hfull=None):
        N = cell.N
        q = np.asarray(q, float)
        if elems is None:
            elems, chars = [(np.eye(2, dtype=int), np.zeros(2))], [1]
        self.q = q
        pts = np.array([(i, j) for i in range(N) for j in range(N)])
        assigned = np.zeros(N*N, bool)
        reps, members = [], []
        for p in range(N*N):
            if assigned[p]:
                continue
            mem, valid = {}, True
            for (g, G0), ch in zip(elems, chars):
                img = (g @ pts[p]) % N
                ix = int(img[0]*N + img[1])
                x = cell.A @ (img/N)
                fac = ch*np.exp(1j*(G0 @ x))
                if ix in mem:
                    if abs(mem[ix] - fac) > 1e-8:
                        valid = False
                else:
                    mem[ix] = fac
            assigned[list(mem)] = True
            if valid:
                reps.append(p); members.append(mem)
        self.idx = np.array(reps, int)
        self.no = len(reps)
        self.real = np.allclose(q, 0) and all(abs(np.imag(f)) < 1e-12 for m in members for f in m.values())
        dt = float if self.real else complex
        E = np.zeros((N*N, self.no), dt)
        for r, mem in enumerate(members):
            for ix, f in mem.items():
                E[ix, r] = f.real if self.real else f
        self.E = E
        self.size = np.array([len(m) for m in members], float)
        self.w = self.size/N**2
        self.trivial = np.allclose(q, 0) and all(c == 1 for c in chars)
        if Hfull is None:
            Hfull = cell.H if np.allclose(q, 0) else shifted_ops(cell, q)
        self.Hop = {k: (v[self.idx] @ E).real if self.real else v[self.idx] @ E for k, v in Hfull.items()
                    if k in ('x', 'y', 'xx', 'yy', 'xy', 'K')}


def sectors(cell, q):
    """All 1D sectors of the reduction subgroup at q (their spectra together give the full spectrum)."""
    Hfull = cell.H if np.allclose(q, 0) else shifted_ops(cell, q)
    return [Sector(cell, q, el, ch, Hfull) for el, ch in sector_groups(cell, q)]


class BlochProblem:
    """Linearization of the hexcell problem about an equilibrium h0 given on the full grid.

    cell: full-grid HexCell (ops = identity). The base potentials are solved in the D6-invariant
    sector; perturbations live in a Sector (default: the whole grid).
    """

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
        self.s = np.sqrt(1 + self.hx**2 + self.hy**2)
        self._base_solve()

    # ---------------------------------------------------------------- geometry (full grid)
    def _coef(self, z0x, z0y, z0xx, z0yy, w, wx, wy, wxx, wyy):
        zt = self.c.zeta[None, :]
        Sx = (z0x[:, None] + zt*wx[:, None])/w[:, None]
        Sy = (z0y[:, None] + zt*wy[:, None])/w[:, None]
        cz = -((z0xx + z0yy)[:, None] + zt*(wxx + wyy)[:, None])/w[:, None] + 2*(Sx*wx[:, None] + Sy*wy[:, None])/w[:, None]
        czz = Sx**2 + Sy**2 + 1/w[:, None]**2
        return Sx, Sy, cz, czz

    def _dcoef(self, lay, d, ix):
        """Perturbations of layer coefficients at sector points ix; d = dict of dh, dhx, ... (no x ncol)."""
        z0x, z0y, z0xx, z0yy, w, wx, wy, wxx, wyy = (v[ix] for v in self.geo[lay])
        s = self.dgeo[lay]
        dz0x, dz0y, dz0xx, dz0yy = (s[0]*d['x'], s[1]*d['y'], s[2]*d['xx'], s[3]*d['yy'])
        dw, dwx, dwy, dwxx, dwyy = (s[4]*d['h'], s[5]*d['x'], s[6]*d['y'], s[7]*d['xx'], s[8]*d['yy'])
        Sx, Sy, cz, czz = (v[ix] for v in self.coef[lay])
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

    # ---------------------------------------------------------------- assembly (sector)
    def _layer_into(self, A, off, lay, S):
        """Write the layer Laplacian rows into A[off:off+n, off:off+n], one zeta level at a time."""
        c = self.c; no, Nz = S.no, c.Nz; n = no*Nz
        Sx, Sy, cz, czz = (v[S.idx] for v in self.coef[lay])
        Hop = S.Hop
        lap = Hop['xx'] + Hop['yy']
        ii = np.arange(no)
        for a in range(Nz):
            blk = np.zeros((no, no, Nz), A.dtype)
            blk[:, :, a] += lap
            blk -= 2*(Sx[:, a, None, None]*Hop['x'][:, :, None] + Sy[:, a, None, None]*Hop['y'][:, :, None])*c.Dz[a][None, None, :]
            blk[ii, ii, :] += czz[:, a, None]*c.Dzz[a][None, :] + cz[:, a, None]*c.Dz[a][None, :]
            A[off + ii*Nz + a, off:off + n] = blk.reshape(no, n)

    def _ncoef(self, lay, lev, ix):
        """c_z = 1/w + hx Sx + hy Sy at a level (normal-flux operator c_z Dz - hx Hx - hy Hy)."""
        Sx, Sy, _, _ = self.coef[lay]
        w = self.geo[lay][4]
        return (1/w + self.hx*Sx[:, lev] + self.hy*Sy[:, lev])[ix]

    def _row(self, coeffz, lev, S, hxc, hyc, dtype):
        """Rows (no x n) of  coeffz*Dz[lev].phi - hxc*Hx phi_lev - hyc*Hy phi_lev  on one layer."""
        c = self.c; no, Nz = S.no, c.Nz
        R = np.zeros((no, no, Nz), dtype)
        ii = np.arange(no)
        R[ii, ii, :] = coeffz[:, None]*c.Dz[lev][None, :]
        R[:, :, lev] -= hxc[:, None]*S.Hop['x'] + hyc[:, None]*S.Hop['y']
        return R.reshape(no, no*Nz)

    def assemble(self, S):
        c = self.c; no, Nz = S.no, c.Nz; n = no*Nz
        dtype = float if S.real else complex
        bordered = S.trivial
        m = 2*n + (1 if bordered else 0)
        A = np.zeros((m, m), dtype)
        self._layer_into(A, 0, 'f', S)
        self._layer_into(A, n, 'a', S)
        rows = lambda off, lev: off + np.arange(no)*Nz + lev
        ix = S.idx
        wf, wa = self.geo['f'][4][ix], self.geo['a'][4][ix]
        z = np.zeros(no)
        rb = rows(0, 0); A[rb, :] = 0
        A[rb, :n] = self._row(1/wf, 0, S, z, z, dtype); A[np.ix_(rb, rows(0, 0))] -= S.Hop['K']
        if bordered:
            A[rb, 2*n] = 1.0; A[2*n, rb] = S.w
        rt = rows(n, Nz-1); A[rt, :] = 0
        A[rt, n:2*n] = self._row(1/wa, Nz-1, S, z, z, dtype); A[np.ix_(rt, rows(n, Nz-1))] += S.Hop['K']
        rf = rows(0, Nz-1); A[rf, :] = 0
        A[rf, rows(0, Nz-1)] = 1.0; A[rf, rows(n, 0)] = -1.0
        ra = rows(n, 0); A[ra, :] = 0
        hx, hy = self.hx[ix], self.hy[ix]
        A[ra, :n] = c.mu*self._row(self._ncoef('f', Nz-1, ix), Nz-1, S, hx, hy, dtype)
        A[ra, n:2*n] = -self._row(self._ncoef('a', 0, ix), 0, S, hx, hy, dtype)
        return A

    def _base_solve(self):
        c = self.c; Nz = c.Nz
        S0 = Sector(c, np.zeros(2), [(g, np.zeros(2)) for g in close_group(D6_GEN)], [1]*12)
        n0 = S0.no*Nz
        A = self.assemble(S0)
        rhs = np.zeros(2*n0 + 1); rhs[np.arange(S0.no)*Nz + Nz-1] = -self.M*self.h[S0.idx]
        sol = _solve(A, rhs)
        self.pf = S0.E @ sol[:n0].reshape(S0.no, Nz)
        self.pa = S0.E @ sol[n0:2*n0].reshape(S0.no, Nz)
        Dz, H = c.Dz, c.H
        top = Nz-1
        Sxf, Syf, _, _ = self.coef['f']
        wf = self.geo['f'][4]
        dzf = self.pf @ Dz.T
        self.Hz = self.H1 - dzf[:, top]/wf
        self.Hx = -(H['x'] @ self.pf[:, top] - Sxf[:, top]*dzf[:, top])
        self.Hy = -(H['y'] @ self.pf[:, top] - Syf[:, top]*dzf[:, top])
        self.Hn = (self.Hz - self.hx*self.Hx - self.hy*self.Hy)/self.s
        # base-derived fields used by the linearization (full grid)
        self.gx = {lay: (H['x'] @ p) @ Dz.T for lay, p in (('f', self.pf), ('a', self.pa))}
        self.gy = {lay: (H['y'] @ p) @ Dz.T for lay, p in (('f', self.pf), ('a', self.pa))}
        self.dz = {'f': dzf, 'a': self.pa @ Dz.T}
        self.dzz = {lay: p @ c.Dzz.T for lay, p in (('f', self.pf), ('a', self.pa))}
        self.hxp = {'f': H['x'] @ self.pf[:, top], 'a': H['x'] @ self.pa[:, 0]}
        self.hyp = {'f': H['y'] @ self.pf[:, top], 'a': H['y'] @ self.pa[:, 0]}

    # ---------------------------------------------------------------- linearization
    def _L1phi(self, lay, dc, ix):
        """(perturbed layer operator) applied to the base potential: (no, Nz, ncol)."""
        dSx, dSy, dcz, dczz = dc
        return (-2*(dSx*self.gx[lay][ix][:, :, None] + dSy*self.gy[lay][ix][:, :, None])
                + dczz*self.dzz[lay][ix][:, :, None] + dcz*self.dz[lay][ix][:, :, None])

    def _sector(self, q, sector):
        if sector is None:
            sector = Sector(self.c, q)
        return sector

    def hessian(self, q, sector=None):
        """K_q = d/dh [kappa + h - P_m] in the Bloch sector q (sector representatives; no x no)."""
        c = self.c; Nz = c.Nz; top = Nz-1
        q = np.asarray(q, float)
        S = self._sector(q, sector)
        no, ix, Hq = S.no, S.idx, S.Hop
        n = no*Nz
        dtype = float if S.real else complex
        I = np.eye(no)
        d = {'h': I, 'x': Hq['x'], 'y': Hq['y'], 'xx': Hq['xx'], 'yy': Hq['yy']}
        dcf, dca = self._dcoef('f', d, ix), self._dcoef('a', d, ix)
        A = self.assemble(S)
        m = A.shape[0]
        R = np.zeros((m, no), dtype)
        R[:n] = -self._L1phi('f', dcf, ix).reshape(n, no)
        R[n:2*n] = -self._L1phi('a', dca, ix).reshape(n, no)
        rows = lambda off, lev: off + np.arange(no)*Nz + lev
        wf, wa = self.geo['f'][4][ix], self.geo['a'][4][ix]
        dzf, dza = self.dz['f'][ix], self.dz['a'][ix]
        R[rows(0, 0)] = (dzf[:, 0]/wf**2)[:, None]*d['h']
        R[rows(n, top)] = (dza[:, top]/wa**2)[:, None]*(-d['h'])
        if S.trivial:
            R[2*n] = 0
        R[rows(0, top)] = -self.M*d['h']
        hx, hy = self.hx[ix], self.hy[ix]
        def dnc(lay, lev, dc):
            Sx, Sy = self.coef[lay][0][ix], self.coef[lay][1][ix]
            w = self.geo[lay][4][ix]; sw = self.dgeo[lay][4]
            return (-sw*d['h']/w[:, None]**2 + d['x']*Sx[:, lev][:, None] + hx[:, None]*dc[0][:, lev, :]
                    + d['y']*Sy[:, lev][:, None] + hy[:, None]*dc[1][:, lev, :])
        tf = dnc('f', top, dcf)*dzf[:, top][:, None] - d['x']*self.hxp['f'][ix][:, None] - d['y']*self.hyp['f'][ix][:, None]
        ta = dnc('a', 0, dca)*dza[:, 0][:, None] - d['x']*self.hxp['a'][ix][:, None] - d['y']*self.hyp['a'][ix][:, None]
        R[rows(n, 0)] = -(c.mu*tf - ta)
        X = _solve(A, R); del A
        pf1 = X[:n].reshape(no, Nz, no)
        dz1 = np.einsum('b,abc->ac', c.Dz[top], pf1)
        p1t = pf1[:, top, :]
        Sxf, Syf = self.coef['f'][0][ix], self.coef['f'][1][ix]
        Hx, Hy, Hz, Hn, s = self.Hx[ix], self.Hy[ix], self.Hz[ix], self.Hn[ix], self.s[ix]
        dHz = -dz1/wf[:, None] + (dzf[:, top]/wf**2)[:, None]*d['h']
        dHx = -Hq['x'] @ p1t + Sxf[:, top][:, None]*dz1 + dcf[0][:, top, :]*dzf[:, top][:, None]
        dHy = -Hq['y'] @ p1t + Syf[:, top][:, None]*dz1 + dcf[1][:, top, :]*dzf[:, top][:, None]
        ds = (hx[:, None]*d['x'] + hy[:, None]*d['y'])/s[:, None]
        dHn = ((dHz - d['x']*Hx[:, None] - hx[:, None]*dHx - d['y']*Hy[:, None] - hy[:, None]*dHy)/s[:, None]
               - (Hn/s)[:, None]*ds)
        chi = c.chi
        dP = chi*(Hx[:, None]*dHx + Hy[:, None]*dHy + Hz[:, None]*dHz) + chi**2*Hn[:, None]*dHn
        return self.curv_jac(S) + I - dP

    def curv_jac(self, S):
        ix, Hq = S.idx, S.Hop
        hx, hy, hxx, hyy, hxy = (v[ix] for v in (self.hx, self.hy, self.hxx, self.hyy, self.hxy))
        s = self.s[ix]
        Nn = (1 + hy**2)*hxx - 2*hx*hy*hxy + (1 + hx**2)*hyy
        dN = ((1 + hy**2)[:, None]*Hq['xx'] + (2*hy*hxx - 2*hx*hxy)[:, None]*Hq['y'] - (2*hy*hxy - 2*hx*hyy)[:, None]*Hq['x']
              - (2*hx*hy)[:, None]*Hq['xy'] + (1 + hx**2)[:, None]*Hq['yy'])
        return -(dN/s[:, None]**3 - (3*Nn/s**5)[:, None]*(hx[:, None]*Hq['x'] + hy[:, None]*Hq['y']))

    def dtn(self, q, sector=None):
        """Hydrodynamic Dirichlet-Neumann operator G_q of the fluid below h0 (sector representatives)."""
        c = self.c; Nz = c.Nz; top = Nz-1
        q = np.asarray(q, float)
        S = self._sector(q, sector)
        no, ix = S.no, S.idx
        n = no*Nz
        dtype = float if S.real else complex
        A = np.zeros((n, n), dtype)
        self._layer_into(A, 0, 'f', S)
        rows = lambda lev: np.arange(no)*Nz + lev
        z = np.zeros(no)
        wf = self.geo['f'][4][ix]
        A[rows(0)] = self._row(1/wf, 0, S, z, z, dtype)
        A[np.ix_(rows(0), rows(0))] -= S.Hop['K']
        A[rows(top)] = 0; A[rows(top), rows(top)] = 1.0
        R = np.zeros((n, no), dtype); R[rows(top)] = np.eye(no)
        phi = _solve(A, R)
        return self._row(self._ncoef('f', top, ix), top, S, self.hx[ix], self.hy[ix], dtype) @ phi


def omega2(K, G, w=None):
    """Eigenvalues omega^2 of G K (symmetrized); w = orbit sizes of a Sector (inner-product weights)."""
    if w is not None:
        d = np.sqrt(np.asarray(w, float))
        K = d[:, None]*K/d[None, :]; G = d[:, None]*G/d[None, :]
    Ks = 0.5*(K + K.conj().T); Gs = 0.5*(G + G.conj().T)
    g, V = np.linalg.eigh(Gs)
    keep = g > 1e-10*np.abs(g).max()
    S = V[:, keep]*np.sqrt(g[keep])
    Mt = S.conj().T @ Ks @ S
    lam, U = np.linalg.eigh(0.5*(Mt + Mt.conj().T))
    vec = S @ U
    if w is not None:
        vec = vec/d[:, None]
    return lam, vec


def spectrum(bp, q, nkeep=None):
    """omega^2 at q from all symmetry sectors (sorted) and per-sector lists."""
    out, per = [], []
    for S in sectors(bp.c, q):
        lam, _ = omega2(bp.hessian(q, S), bp.dtn(q, S), S.size)
        lam = np.sort(lam)
        per.append(lam[:nkeep] if nkeep else lam)
        out.extend(lam)
    out = np.sort(out)
    return (out[:nkeep] if nkeep else out), per


class GoldstoneCorrection:
    """Acoustic-sum-rule (Goldstone) correction of the discrete Hessian.

    The discrete K does not annihilate the translation modes t_i = d_i h exactly (an error localized
    at steep spike tips). Two corrections, both built from fields attached to the tip at the origin:
      mode 'proj':  Delta K = - sum t_i X_ij t_j^T,  X = S^-1 T S^-1  (S = t^T t, T = t^T K t),
                    so that <t_i|K + Delta K|t_j> = 0 at Gamma;
      mode 'defl':  Delta K = - sum u_i (T^-1)_ij u_j^T,  u = K t,  so that (K + Delta K) t = 0 at Gamma.
    Bloch form: the fields carry e^{-iq.r(x)}, r = position relative to the nearest tip (averaged over
    equidistant images), i.e. the correction is a tip-local operator, as for the acoustic sum rule on
    force constants.
    """

    def __init__(self, bp, mode='proj'):
        c = bp.c
        self.mode = mode
        q0 = np.zeros(2)
        t = np.stack([c.H['x'] @ bp.h, c.H['y'] @ bp.h], 1)
        u = np.zeros_like(t)
        for S in sectors(c, q0):
            ts = t[S.idx]
            proj = S.E @ ts
            mask = np.abs(np.sum(proj*t, 0)) > 0.5*np.sum(t*t, 0)
            if not mask.any():
                continue
            K = bp.hessian(q0, S)
            d = np.sqrt(S.size)
            Kw = d[:, None]*K/d[None, :]
            Ksym = (0.5*(Kw + Kw.T))*d[None, :]/d[:, None]
            for i in np.where(mask)[0]:
                u[:, i] = (S.E @ (Ksym @ ts[:, i])).real
        self.t, self.u = t, u
        T = 0.5*(t.T @ u + (t.T @ u).T)
        Sg = t.T @ t
        self.T, self.S = T, Sg
        if mode == 'proj':
            Si = np.linalg.inv(Sg)
            self.F, self.X = t, Si @ T @ Si
        else:
            self.F, self.X = u, np.linalg.inv(T)
        self.defect = np.linalg.eigvalsh(np.linalg.solve(Sg, T))
        # nearest-tip images (ties averaged)
        A = c.A
        imgs = np.array([A @ np.array([a, b]) for a in range(-2, 3) for b in range(-2, 3)])
        self.r = []
        for x in c.xy:
            dd = np.linalg.norm(x[None, :] - imgs, axis=1)
            sel = np.where(dd < dd.min() + 1e-9*(1 + dd.min()))[0]
            self.r.append(x[None, :] - imgs[sel])
        self.rmax = max(len(r) for r in self.r)
        self.loc = float(np.sum((t**2)[[np.min(np.linalg.norm(r, axis=1)) < 0.5*np.linalg.norm(A[:, 0]) for r in self.r]])/np.sum(t**2))

    def phase(self, q):
        q = np.asarray(q, float)
        return np.array([np.mean(np.exp(-1j*(r @ q))) for r in self.r])

    def matrix(self, q, S):
        """Delta K_q (to be ADDED to K) in sector S."""
        U = self.F*self.phase(q)[:, None]
        Dfull = -(U @ self.X @ U.conj().T)
        D = Dfull[S.idx] @ S.E
        return D.real if S.real else D


def spectrum_corrected(bp, q, gc, nkeep=None):
    """omega^2 at q with the Goldstone correction K + Delta K_q, all sectors."""
    out = []
    for S in sectors(bp.c, q):
        K = bp.hessian(q, S) + gc.matrix(q, S)
        lam, _ = omega2(K, bp.dtn(q, S), S.size)
        out.extend(lam)
    out = np.sort(out)
    return out[:nkeep] if nkeep else out


def full_operators(bp, q, gc=None):
    """Full-grid K_q (optionally Goldstone-corrected) and G_q assembled from the symmetry sectors:
    X_full = sum_S E_S X_S diag(1/size_S) E_S^H  (sector solves are 2-4x smaller than the full one)."""
    N2 = bp.c.N**2
    K = np.zeros((N2, N2), complex); G = np.zeros((N2, N2), complex)
    for S in sectors(bp.c, q):
        KS = bp.hessian(q, S)
        if gc is not None:
            KS = KS + gc.matrix(q, S)
        GS = bp.dtn(q, S)
        P = (S.E/S.size[None, :]).conj().T
        K += S.E @ KS @ P
        G += S.E @ GS @ P
    return K, G
