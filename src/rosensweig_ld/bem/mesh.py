"""Periodic, radially graded P2 triangulation of the hexagonal cell (Wigner-Seitz hexagon).

Concentric hexagonal rings i = 0..n around the cell centre (the spike tip) at vertex radii
rho_i = R_ws g(i/n), g(t) = t^p (p = 1: uniform), ring i carrying 6i vertices; triangles
between neighbouring rings as in the regular triangular lattice. The mesh is invariant
under C6v about the centre. Nodes on the WS boundary are identified by lattice
translations (3 n^2 vertices, 12 n^2 P2 nodes on the torus).

The surface is the graph z = zeta(x, y) with zeta given at the nodes (dofs) and
interpolated quadratically on each triangle (straight-sided in x, y: the midpoint nodes
sit at the edge midpoints).

Local node order of a triangle: vertices 0, 1, 2, then midpoints of edges 01, 12, 20.
"""

import numpy as np

from .green import Lattice


def p2_shape(u, v):
    """P2 shape functions and (d/du, d/dv) at reference points (arrays)."""
    u = np.asarray(u, float)
    v = np.asarray(v, float)
    w = 1.0 - u - v
    N = np.stack([w * (2 * w - 1), u * (2 * u - 1), v * (2 * v - 1),
                  4 * w * u, 4 * u * v, 4 * v * w], -1)
    Nu = np.stack([-(4 * w - 1), 4 * u - 1, 0 * u, 4 * (w - u), 4 * v, -4 * v], -1)
    Nv = np.stack([-(4 * w - 1), 0 * u, 4 * v - 1, -4 * u, 4 * u, 4 * (w - v)], -1)
    return N, Nu, Nv


REF_NODES = np.array([[0, 0], [1, 0], [0, 1], [0.5, 0], [0.5, 0.5], [0, 0.5]], float)


class HexMesh:
    def __init__(self, n=12, p=1.0, kp=1.0, lat=None):
        self.lat = Lattice(kp) if lat is None else lat
        self.n, self.p = n, p
        R = self.lat.R_ws
        rho = R * (np.arange(n + 1) / n) ** p
        ang = np.deg2rad(60 * np.arange(7))
        corner = np.stack([np.cos(ang), np.sin(ang)], -1)     # V_s on the unit "hexagon"

        def ring_point(i, s, j):  # ring i, side s, step j (0..i)
            if i == 0:
                return np.zeros(2)
            t = j / i
            return rho[i] * ((1 - t) * corner[s] + t * corner[s + 1])

        tris = []
        for i in range(1, n + 1):
            for s in range(6):
                O = [ring_point(i, s, j) for j in range(i + 1)]
                I = [ring_point(i - 1, s, j) for j in range(i)] if i > 1 else [np.zeros(2)]
                for j in range(i):
                    tris.append((O[j], O[j + 1], I[min(j, len(I) - 1)] if i > 1 else I[0]))
                for j in range(i - 1):
                    tris.append((I[j], O[j + 1], I[j + 1]))
        V = np.array(tris)                                    # Ne x 3 x 2
        # counter-clockwise orientation (normal +z)
        e1, e2 = V[:, 1] - V[:, 0], V[:, 2] - V[:, 0]
        cr = e1[:, 0] * e2[:, 1] - e1[:, 1] * e2[:, 0]
        flip = cr < 0
        V[flip] = V[flip][:, [0, 2, 1]]
        mids = np.stack([(V[:, 0] + V[:, 1]) / 2, (V[:, 1] + V[:, 2]) / 2, (V[:, 2] + V[:, 0]) / 2], 1)
        self.elem_xy = np.concatenate([V, mids], 1)           # Ne x 6 x 2 (local, unwrapped)
        # dofs: identify periodic images
        ainv = np.linalg.inv(self.lat.a)
        keys = {}
        dof_xy = []
        E = np.zeros(self.elem_xy.shape[:2], int)
        for e in range(len(self.elem_xy)):
            for a_ in range(6):
                xy = self.elem_xy[e, a_]
                f = xy @ ainv
                f = f - np.floor(f + 1e-9)
                k = tuple(np.round(f * 1e8).astype(np.int64) % 100000000)
                if k not in keys:
                    keys[k] = len(dof_xy)
                    dof_xy.append(xy.copy())
                E[e, a_] = keys[k]
        self.elem_dof = E
        self.xy = np.array(dof_xy)
        self.N = len(self.xy)
        self.Ne = len(E)
        # integration weights of the flat (zeta = 0) cell: sum = cell area
        self.area = self.lat.area

    # ------------------------------------------------------------ helpers
    def sample(self, f):
        """f(xy) evaluated at the dofs."""
        return f(self.xy)

    def from_fourier(self, cell, c):
        """Nodal values of sum_G c_G exp(i G.x) for a HexCell with the same kp."""
        return (np.exp(1j * self.xy @ cell.G.T) @ c).real

    def nodal_gradient(self, f):
        """Horizontal gradient of the P2 interpolant of nodal f, averaged over the
        elements sharing each node (N x 2)."""
        N, Nu, Nv = p2_shape(REF_NODES[:, 0], REF_NODES[:, 1])   # 6 (points) x 6 (funcs)
        X = self.elem_xy
        fe = f[self.elem_dof]                                   # Ne x 6
        xu = np.einsum("pa,ead->epd", Nu, X)                    # Ne x 6pts x 2
        xv = np.einsum("pa,ead->epd", Nv, X)
        fu = np.einsum("pa,ea->ep", Nu, fe)
        fv = np.einsum("pa,ea->ep", Nv, fe)
        det = xu[..., 0] * xv[..., 1] - xu[..., 1] * xv[..., 0]
        gx = (fu * xv[..., 1] - fv * xu[..., 1]) / det
        gy = (-fu * xv[..., 0] + fv * xu[..., 0]) / det
        out = np.zeros((self.N, 2), np.result_type(f, float))
        cnt = np.zeros(self.N)
        np.add.at(out[:, 0], self.elem_dof.ravel(), gx.ravel())
        np.add.at(out[:, 1], self.elem_dof.ravel(), gy.ravel())
        np.add.at(cnt, self.elem_dof.ravel(), 1.0)
        return out / cnt[:, None]


def _patch_stencils(mesh, deg=4):
    """Sparse (N x N) matrices Dx, Dy: gradient at each node from a least-squares
    polynomial fit of degree `deg` to the nodal values on a two-ring element patch."""
    from scipy.sparse import csr_matrix
    E, X, xy = mesh.elem_dof, mesh.elem_xy, mesh.xy
    node_elems = [[] for _ in range(mesh.N)]
    for e in range(mesh.Ne):
        for a_ in range(3):
            node_elems[E[e, a_]].append(e)
    pw = [(i, j) for i in range(deg + 1) for j in range(deg + 1 - i)]
    rows, cols, vx, vy, vxx, vxy, vyy, v0 = [], [], [], [], [], [], [], []
    hs = np.zeros(mesh.N)
    for d in range(mesh.N):
        els = set()
        for e in np.where((E == d).any(1))[0]:
            for a_ in range(3):
                els.update(node_elems[E[e, a_]])
        pts = {}
        for e in els:
            # shift the element so that its copy of the patch lies around node d
            loc = X[e] - xy[d]
            sh, _ = mesh.lat.reduce(loc.mean(0))
            loc = loc - (loc.mean(0) - sh)
            for a_ in range(6):
                pts[E[e, a_]] = loc[a_]
        ids = np.array(list(pts.keys()))
        P = np.array([pts[i] for i in ids])
        h = np.sqrt(np.max(np.sum(P**2, 1)))
        Pn = P / h
        k = len(pw)
        while k > 3 and len(ids) < 1.5 * k:
            k -= 1
        A = np.stack([Pn[:, 0] ** i * Pn[:, 1] ** j for i, j in pw[:k]], 1)
        w = 1.0 / (0.05 + np.sum(Pn**2, 1))
        C = np.linalg.pinv(A * w[:, None]) * w[None, :]       # coefficients = C @ f
        ix = pw[:k].index((1, 0))
        iy = pw[:k].index((0, 1))
        rows += [d] * len(ids)
        cols += list(ids)
        vx += list(C[ix] / h)
        vy += list(C[iy] / h)
        vxx += list(2 * C[pw[:k].index((2, 0))] / h**2)
        vxy += list(C[pw[:k].index((1, 1))] / h**2)
        vyy += list(2 * C[pw[:k].index((0, 2))] / h**2)
        v0 += list(C[pw[:k].index((0, 0))])
        hs[d] = np.sqrt(np.mean(np.sum(P**2, 1)))
    shp = (mesh.N, mesh.N)
    mk = lambda v: csr_matrix((v, (rows, cols)), shp)
    mesh._fit0 = (mk(v0), hs)
    return mk(vx), mk(vy), mk(vxx), mk(vxy), mk(vyy)


def gradient_operator(mesh):
    """Sparse (Dx, Dy) at the nodes (degree-4 patch fits, O(h^4))."""
    if not hasattr(mesh, "_grad"):
        mesh._grad = _patch_stencils(mesh)
    return mesh._grad[:2]


def fit_defect_operator(mesh):
    """(L, h): L = I - D0 with D0 the patch-fit value at each node (L f = O(h^5) for
    smooth f, O(1) for grid-scale oscillations, which the fits do not see), h the rms
    patch radius per node."""
    from scipy.sparse import identity
    if not hasattr(mesh, "_grad"):
        mesh._grad = _patch_stencils(mesh)
    D0, hs = mesh._fit0
    return (identity(mesh.N, format="csr") - D0).tocsr(), hs


def hessian_operator(mesh):
    """Sparse (Dxx, Dxy, Dyy) at the nodes from the same single patch fit (compact: no
    composition of first-derivative stencils, which would leave grid-scale modes soft)."""
    if not hasattr(mesh, "_grad"):
        mesh._grad = _patch_stencils(mesh)
    return mesh._grad[2:]


POWERS4 = [(i, j) for i in range(5) for j in range(5 - i)]


def geometry_fit(mesh, deg=4):
    """Per-element polynomial surface reconstruction z_e(x, y) = sum_k c_k xi^i eta^j,
    (xi, eta) = (xy - centre_e) / scale_e, fitted by weighted least squares to the nodal
    heights on the one-ring element patch and constrained to interpolate the element's own
    six nodes (so neighbouring elements meet at the nodes; elsewhere the gap is O(h^(deg+1))).

    Returns dict with patch dofs (Ne x P, padded with -1), maps (Ne x K x P): c_e = M_e f[patch],
    centres (Ne x 2), scales (Ne), powers (K x 2)."""
    if hasattr(mesh, "_geofit"):
        return mesh._geofit
    E, X = mesh.elem_dof, mesh.elem_xy
    pw = [(i, j) for i in range(deg + 1) for j in range(deg + 1 - i)]
    K = len(pw)
    vert_elems = [[] for _ in range(mesh.N)]
    for e in range(mesh.Ne):
        for a_ in range(3):
            vert_elems[E[e, a_]].append(e)
    patches, maps = [], []
    cen = X[:, :3].mean(1)
    scl = np.sqrt(np.max(np.sum((X[:, :3] - cen[:, None]) ** 2, -1), 1))
    for e in range(mesh.Ne):
        els = set()
        for a_ in range(3):
            els.update(vert_elems[E[e, a_]])
        pts = {}
        for f in els:
            loc = X[f] - cen[e]
            sh, _ = mesh.lat.reduce(loc.mean(0))
            loc = loc - (loc.mean(0) - sh)
            for a_ in range(6):
                pts[E[f, a_]] = loc[a_]
        ids = np.array(list(pts.keys()))
        P = np.array([pts[i] for i in ids]) / scl[e]
        A = np.stack([P[:, 0] ** i * P[:, 1] ** j for i, j in pw], 1)
        w = 1.0 / (0.1 + np.sum(P**2, 1))
        own = np.array([list(ids).index(E[e, a_]) for a_ in range(6)])
        Bc = A[own]
        Kmat = np.zeros((K + 6, K + 6))
        Kmat[:K, :K] = A.T @ (w[:, None] * A)
        Kmat[:K, K:] = Bc.T
        Kmat[K:, :K] = Bc
        R = np.zeros((K + 6, len(ids)))
        R[:K] = A.T * w[None, :]
        R[K + np.arange(6), own] = 1.0
        M = np.linalg.lstsq(Kmat, R, rcond=None)[0][:K]
        patches.append(ids)
        maps.append(M)
    P = max(len(p) for p in patches)
    pd = -np.ones((mesh.Ne, P), int)
    pm = np.zeros((mesh.Ne, K, P))
    for e in range(mesh.Ne):
        pd[e, :len(patches[e])] = patches[e]
        pm[e, :, :len(patches[e])] = maps[e]
    mesh._geofit = dict(patch=pd, maps=pm, centres=cen, scales=scl, powers=np.array(pw))
    return mesh._geofit


def geometry_coeffs(mesh, zeta):
    g = geometry_fit(mesh)
    zp = np.where(g["patch"] >= 0, np.asarray(zeta)[np.maximum(g["patch"], 0)], 0.0)
    return np.einsum("ekp,ep->ek", g["maps"], zp)


def _frac(f):
    f = np.mod(f, 1.0)
    f[f >= 1.0] = 0.0
    return f


def _dof_lookup(mesh):
    if not hasattr(mesh, "_lookup"):
        from scipy.spatial import cKDTree
        ainv = np.linalg.inv(mesh.lat.a)
        mesh._lookup = cKDTree(_frac(mesh.xy @ ainv), boxsize=1.0)
        mesh._ainv = ainv
    return mesh._lookup


def _find_dofs(mesh, xy):
    tree = _dof_lookup(mesh)
    d, i = tree.query(_frac(np.asarray(xy) @ mesh._ainv))
    if d.max() > 1e-6:
        raise KeyError(f"no dof at a mapped point (distance {d.max():.2e})")
    return i


def _blend(r, r1, r2):
    """C2 step: 0 for r <= r1, 1 for r >= r2."""
    t = np.clip((r - r1) / (r2 - r1), 0.0, 1.0)
    return t**3 * (10 - 15 * t + 6 * t**2)


def deformed(mesh, F, core=None):
    """Copy of a kp = 1 mesh under x -> F x (lattice deformed with it).

    core = (r1, r2): the map is x + s(|x|) (F - I) x instead, with s = 0 inside r1 and 1 outside
    r2 (r2 below the cell's inradius, so the map is affine where the cell is periodic). The
    elements round the cell centre then keep their shape, and the discretisation error of a
    sharp peak there does not change with F; needed when the energy change under F is small
    next to that error (shear stiffness of tall spikes)."""
    import copy
    m = copy.copy(mesh)
    for k in ("_grad", "_geofit", "_lookup", "_ainv", "_orbits", "_massw", "_fit0", "_fe"):
        m.__dict__.pop(k, None)
    F = np.asarray(F, float)
    m.lat = Lattice(mesh.lat.kp, F @ mesh.lat.F)
    if core is None:
        m.elem_xy = mesh.elem_xy @ F.T
        m.xy = mesh.xy @ F.T
    else:
        r1, r2 = core
        if r2 >= 0.5 * mesh.lat.alen:
            raise ValueError("core radius r2 must lie inside the cell's inradius")
        D = F - np.eye(2)

        def phi(x):
            return x + _blend(np.hypot(x[..., 0], x[..., 1]), r1, r2)[..., None] * (x @ D.T)

        m.elem_xy = phi(mesh.elem_xy)
        m.xy = phi(mesh.xy)
    m.area = m.lat.area
    m.group = "c2v" if not np.allclose(F, F[0, 0] * np.eye(2)) else getattr(mesh, "group", "c6v")
    return m


def c6v_orbits(mesh):
    """Node permutations of the symmetry operations about the cell centre and the orbits:
    C6v (12 operations) for the hexagonal mesh, C2v (the two mirrors through the axes)
    for a mesh deformed by a diagonal F.

    Returns dict: perm (12 x N, node j -> perm[g, j] = node at g x_j), rep (M orbit
    representatives), orbit (N: orbit index of each node), E (N x M 0/1 expansion matrix of
    C6v-invariant functions), size (M)."""
    if hasattr(mesh, "_orbits"):
        return mesh._orbits
    ops = []
    if getattr(mesh, "group", "c6v") == "c2v":
        ops = [np.diag(d) for d in ([1.0, 1.0], [1.0, -1.0], [-1.0, 1.0], [-1.0, -1.0])]
    for k in range(6 if not ops else 0):
        a = np.pi / 3 * k
        R = np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])
        ops += [R, R @ np.diag([1.0, -1.0])]
    perm = np.array([_find_dofs(mesh, mesh.xy @ g.T) for g in ops])
    orbit = -np.ones(mesh.N, int)
    rep = []
    for j in range(mesh.N):
        if orbit[j] < 0:
            orbit[perm[:, j]] = len(rep)
            rep.append(j)
    rep = np.array(rep)
    E = np.zeros((mesh.N, len(rep)))
    E[np.arange(mesh.N), orbit] = 1.0
    mesh._orbits = dict(perm=perm, rep=rep, orbit=orbit, E=E, size=E.sum(0))
    return mesh._orbits


def mass_weights(mesh, nq=6):
    """w with w . zeta = int zeta dx dy over the cell, for the degree-4 reconstruction."""
    if hasattr(mesh, "_massw"):
        return mesh._massw
    from .assemble import tri_rule
    g = geometry_fit(mesh)
    RU, RV, RW = tri_rule(nq)
    X = mesh.elem_xy
    w = np.zeros(mesh.N)
    pw = g["powers"]
    for e in range(mesh.Ne):
        a, b = X[e, 1] - X[e, 0], X[e, 2] - X[e, 0]
        J2 = abs(a[0] * b[1] - a[1] * b[0])
        xy = X[e, 0] + RU[:, None] * a + RV[:, None] * b
        xi = (xy - g["centres"][e]) / g["scales"][e]
        mom = np.array([np.sum(RW * xi[:, 0] ** i * xi[:, 1] ** j) for i, j in pw]) * J2
        P = g["patch"][e]
        ok = P >= 0
        np.add.at(w, P[ok], mom @ g["maps"][e][:, ok])
    mesh._massw = w
    return w


def fe_operators(mesh, nq=3):
    """P2 finite-element operators on the (straight-sided) mesh, for weak forms:
    Gx, Gy (sparse, Ne*nq^2 x N): nodal values -> d/dx, d/dy at the quadrature points;
    w (Ne*nq^2): quadrature weights (dx dy); Mc: consistent mass matrix and its LU (Mlu);
    Nm: nodal values -> values at the quadrature points (for Bloch derivatives).
    A weak residual r_i = int phi_i g is turned into nodal values by Mc^-1 r (the L2
    projection), which keeps the full grid-scale stiffness of the weak operator."""
    if hasattr(mesh, "_fe"):
        return mesh._fe
    from scipy.sparse import csr_matrix, csc_matrix
    from scipy.sparse.linalg import splu
    from .assemble import tri_rule
    RU, RV, RW = tri_rule(nq)
    Nq = len(RU)
    N, Nu, Nv = p2_shape(RU, RV)
    X = mesh.elem_xy
    a = X[:, 1] - X[:, 0]
    b = X[:, 2] - X[:, 0]
    det = a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]
    # d/dx = (b_y d/du - a_y d/dv) / det, d/dy = (-b_x d/du + a_x d/dv) / det
    dx = (b[:, 1, None, None] * Nu[None] - a[:, 1, None, None] * Nv[None]) / det[:, None, None]
    dy = (-b[:, 0, None, None] * Nu[None] + a[:, 0, None, None] * Nv[None]) / det[:, None, None]
    rows = np.repeat(np.arange(mesh.Ne * Nq), 6)
    cols = np.repeat(mesh.elem_dof[:, None, :], Nq, 1).ravel()
    shp = (mesh.Ne * Nq, mesh.N)
    Gx = csr_matrix((dx.ravel(), (rows, cols)), shp)
    Gy = csr_matrix((dy.ravel(), (rows, cols)), shp)
    Nm = csr_matrix((np.broadcast_to(N[None], dx.shape).ravel(), (rows, cols)), shp)
    w = (np.abs(det)[:, None] * RW[None]).ravel()
    Mc = csc_matrix(Nm.T @ (Nm.multiply(w[:, None])))
    mesh._fe = dict(Gx=Gx, Gy=Gy, GxT=Gx.T.tocsr(), GyT=Gy.T.tocsr(), w=w, Mc=Mc, Mlu=splu(Mc),
                    Nm=Nm.tocsr())
    return mesh._fe


def interpolate(mesh, values, xy, k=16):
    """P2 interpolation of nodal `values` (N, or N x K) of a periodic mesh at points xy (P x 2);
    used to transfer a state between meshes (e.g. to a mesh graded more strongly to the tip)."""
    from scipy.spatial import cKDTree
    X = mesh.elem_xy
    if not hasattr(mesh, "_ctree"):
        mesh._ctree = cKDTree(X[:, :3].mean(1))
    tree = mesh._ctree
    values = np.asarray(values)
    xy = np.atleast_2d(np.asarray(xy, float))
    red, _ = mesh.lat.reduce(xy)
    a = mesh.lat.a
    shifts = np.array([[0, 0], [1, 0], [-1, 0], [0, 1], [0, -1], [1, -1], [-1, 1]]) @ a
    out = np.full((len(xy),) + values.shape[1:], np.nan)
    todo = np.ones(len(xy), bool)
    # nearest centroids first; large (outer) elements can be missed, so widen the search
    for kk, sh in [(kk, sh) for kk in (k, 8 * k, mesh.Ne) for sh in shifts]:
        if not todo.any():
            break
        idx = np.where(todo)[0]
        p = red[idx] + sh
        _, cand = tree.query(p, k=min(kk, mesh.Ne))
        cand = cand.reshape(len(p), -1)
        for j in range(cand.shape[1]):
            e = cand[:, j]
            v0, v1, v2 = X[e, 0], X[e, 1], X[e, 2]
            A = np.stack([v1 - v0, v2 - v0], -1)               # P x 2 x 2 (columns)
            uv = np.linalg.solve(A, (p - v0)[..., None])[..., 0]
            u, v = uv[:, 0], uv[:, 1]
            ok = (u >= -1e-9) & (v >= -1e-9) & (u + v <= 1 + 1e-9) & todo[idx]
            if not ok.any():
                continue
            Nsh, _, _ = p2_shape(u[ok], v[ok])
            vals = values[mesh.elem_dof[e[ok]]]                 # n x 6 (x K)
            out[idx[ok]] = np.einsum("pa,pa...->p...", Nsh, vals)
            todo[idx[ok]] = False
    if todo.any():
        raise ValueError(f"{todo.sum()} points not located in the mesh")
    return out
