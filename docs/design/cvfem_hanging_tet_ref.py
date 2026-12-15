"""Vertex-centred CVFEM diffusion on Tet4 meshes with one level of red refinement: reference for hanging nodes.

Unit cube, n^3 cells, 6 Kuhn tets per cell; the coarse tets whose centroid lies in (lo, hi)^3 are split into 8
with MARS's red refinement (core/mars_tet_red.hpp: corner children and the octahedron cut along 02-13 of the parent's
node order). New nodes are the coarse edge midpoints, so the only hanging nodes are edge midpoints (parents: the two
edge ends, weight 1/2).

The CVFEM element is MARS's (fem/mars_cvfem_tet_area.hpp): the median dual, one sub-control surface per edge, the
quad [edge midpoint, face centroid, tet centroid, other face centroid], flux -grad(u).A with the tet's constant
gradient. On a coarse face against four fine triangles, the coarse side of the face is split among the three coarse
corners (quads to the face centroid G) and the fine side among the six fine nodes. Where a corner x meets an edge
midpoint m = m_xy, two pieces carry no element flux: m's median-dual part of the corner triangle (x, m_xy, m_xz) and
half of m's part of the middle triangle (the triangle m, G, midpoint(m_xy, m_xz)). Variants as in
cvfem_hanging_ref.py: free, free+if, tied, tied+if.

Claim checked here: in every split face the two pieces from x to m_xy and the two from y to m_xy have the same area
(|face| / 8 each) and the same coarse gradient, so after P^T folds m's row into x and y their fluxes cancel exactly:
tied+if = tied for any field. On tets the hanging nodes need only the constraint.
"""
import argparse
import itertools

import numpy as np

# Kuhn tets of the unit cell: the lattice offsets of the path 000 -> 111 along the axes in each order
KUHN = []
for perm in itertools.permutations(range(3)):
    v = [0, 0, 0]
    path = [tuple(v)]
    for k in perm:
        v[k] = 1
        path.append(tuple(v))
    KUHN.append(path)
# MARS's red refinement: nodes 0..3 the parent, 4..9 the midpoints 01, 02, 03, 12, 13, 23
RED = [[0, 4, 5, 6], [4, 1, 7, 8], [5, 7, 2, 9], [6, 8, 9, 3], [4, 5, 6, 8], [4, 5, 8, 7], [5, 6, 8, 9], [5, 8, 7, 9]]
EDGES = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
FACES = [(1, 2, 3), (0, 2, 3), (0, 1, 3), (0, 1, 2)]  # face opposite node i


def signed_volume(X):
    return np.linalg.det(np.array([X[1] - X[0], X[2] - X[0], X[3] - X[0]])) / 6.0


def gradients(X):
    """Constant gradients of the 4 linear shape functions"""
    J = np.array([X[1] - X[0], X[2] - X[0], X[3] - X[0]]).T     # dx / dxi
    gi = np.linalg.inv(J)                                       # dxi / dx
    g = np.zeros((4, 3))
    g[1:] = gi
    g[0] = -gi.sum(axis=0)
    return g


def polygon_area(P):
    """Area vector of a planar polygon"""
    P = np.asarray(P)
    A = np.zeros(3)
    for i in range(1, len(P) - 1):
        A += 0.5 * np.cross(P[i] - P[0], P[i + 1] - P[0])
    return A


class Mesh:
    def __init__(self, n, box=(0.25, 0.75), distort=0.0):
        self.n, self.distort = n, distort
        L = 2 * n
        self.h = 1.0 / L
        self.id, pts = {}, []

        def node(p):
            if p not in self.id:
                self.id[p] = len(pts)
                pts.append(None)
            return self.id[p]

        # coarse tets, positively oriented
        coarse = []
        for c in itertools.product(range(n), repeat=3):
            for path in KUHN:
                lat = [tuple(2 * c[k] + 2 * v[k] for k in range(3)) for v in path]
                X = [self.coarse_vertex(p) for p in lat]
                if signed_volume(X) < 0:
                    lat[2], lat[3] = lat[3], lat[2]
                coarse.append(lat)
        self.coarse = coarse
        self.refined = set()
        for t, lat in enumerate(coarse):
            ctr = np.mean([self.coarse_vertex(p) for p in lat], axis=0)
            if all(box[0] < x < box[1] for x in ctr):
                self.refined.add(t)
        # elements: (lattice nodes, coarse index, refined?)
        self.elems = []
        for t, lat in enumerate(coarse):
            if t in self.refined:
                mids = [tuple((lat[a][k] + lat[b][k]) // 2 for k in range(3)) for a, b in EDGES]
                nodes10 = lat + mids
                for ch in RED:
                    self.elems.append(([nodes10[i] for i in ch], t, True))
            else:
                self.elems.append((lat, t, False))
        for lat, _, _ in self.elems:
            for p in lat:
                node(p)
        self.pts = np.zeros((len(self.id), 3))
        for p, i in self.id.items():
            if all(q % 2 == 0 for q in p):
                self.pts[i] = self.coarse_vertex(p)
        # a midpoint: the average of the ends of the coarse edge it splits (it is a lattice point with an odd coordinate)
        self.parent_edge = {}
        for t in self.refined:
            lat = coarse[t]
            for a, b in EDGES:
                m = tuple((lat[a][k] + lat[b][k]) // 2 for k in range(3))
                self.parent_edge[m] = (lat[a], lat[b])
                self.pts[self.id[m]] = 0.5 * (self.pts[self.id[lat[a]]] + self.pts[self.id[lat[b]]])
        self.boundary = np.array([any(q == 0 or q == L for q in p) for p in sorted(self.id, key=self.id.get)])
        self._hanging()
        self._split_faces()

    def coarse_vertex(self, p):
        x = np.array(p, float) * self.h
        a = self.distort
        s = np.sin(np.pi * x)
        s2 = np.sin(2 * np.pi * x)
        return x + a * s[0] * s[1] * s[2] * np.array([1.0, 0.7, -0.5]) + \
            0.5 * a * np.array([s2[1] * s[0] * s[2], s[0] * s2[2] * s[1], s2[0] * s[1] * s[2]])

    def _hanging(self):
        """Edge midpoints of refined tets on an edge of an unrefined tet"""
        coarse_edges = set()
        for t, lat in enumerate(self.coarse):
            if t not in self.refined:
                for a, b in EDGES:
                    coarse_edges.add(frozenset((lat[a], lat[b])))
        self.links = {}
        for m, (p, q) in self.parent_edge.items():
            if frozenset((p, q)) in coarse_edges:
                self.links[self.id[m]] = {self.id[p]: 0.5, self.id[q]: 0.5}

    def _split_faces(self):
        """Faces of unrefined tets whose neighbour is refined: (coarse tet, face as 3 lattice points)"""
        owner = {}
        for t, lat in enumerate(self.coarse):
            for f in FACES:
                owner.setdefault(frozenset(lat[i] for i in f), []).append(t)
        self.split = []
        for face, ts in owner.items():
            if len(ts) == 2:
                a, b = ts
                if (a in self.refined) != (b in self.refined):
                    t = b if a in self.refined else a
                    lat = self.coarse[t]
                    self.split.append((t, [p for p in lat if p in face]))
        # fine faces of refined tets (to find the fine tet behind a piece)
        self.fine_face = {}
        for lat, t, ref in self.elems:
            if ref:
                for f in FACES:
                    self.fine_face[frozenset(lat[i] for i in f)] = lat

    def assemble(self, interface, grad_side='coarse'):
        N = len(self.id)
        K = np.zeros((N, N))
        V = np.zeros(N)
        self.faces = []                              # (L, R, area L->R, element nodes, grad N . area)
        for lat, _, _ in self.elems:
            ids = [self.id[p] for p in lat]
            X = self.pts[ids]
            vol = abs(signed_volume(X))
            g = gradients(X)
            C = X.mean(axis=0)
            for i in range(4):
                V[ids[i]] += vol / 4
            for L_, R_ in EDGES:
                a, b = [k for k in range(4) if k not in (L_, R_)]
                M = 0.5 * (X[L_] + X[R_])
                Fa = (X[L_] + X[R_] + X[a]) / 3
                Fb = (X[L_] + X[R_] + X[b]) / 3
                A = polygon_area([M, Fa, C, Fb])
                if A @ (X[R_] - X[L_]) < 0:
                    A = -A
                coef = -(g @ A)
                self.faces.append((ids[L_], ids[R_], A, ids, -coef))
                for c in range(4):
                    K[ids[L_], ids[c]] += coef[c]
                    K[ids[R_], ids[c]] -= coef[c]
        self.pieces = []
        if interface:
            self._interface(K, grad_side)
        return K, V

    def _interface(self, K, grad_side):
        P = lambda p: self.pts[self.id[p]]
        mid = lambda p, q: tuple((p[k] + q[k]) // 2 for k in range(3))
        for t, face in self.split:
            lat = self.coarse[t]
            ids = [self.id[p] for p in lat]
            Xc = self.pts[ids]
            gc = gradients(Xc)
            out = np.mean([P(p) for p in face], axis=0) - Xc.mean(axis=0)
            G = np.mean([P(p) for p in face], axis=0)
            for x in face:
                y, z = [p for p in face if p != x]
                mxy, mxz = mid(x, y), mid(x, z)
                gx = (P(x) + P(mxy) + P(mxz)) / 3                       # centroid of the corner triangle
                for m, other in ((mxy, mxz), (mxz, mxy)):
                    mm = 0.5 * (P(m) + P(other))
                    corner_part = [P(m), mm, gx, 0.5 * (P(m) + P(x))]     # m's part of triangle (x, mxy, mxz)
                    middle_half = [P(m), G, mm]                           # half of m's part of the middle triangle
                    for poly, fine_face in ((corner_part, (x, mxy, mxz)), (middle_half, (mxy, mid(y, z), mxz))):
                        A = polygon_area(poly)
                        if A @ out < 0:
                            A = -A
                        if grad_side == 'coarse':
                            rows, g = ids, gc
                        else:
                            flat = self.fine_face[frozenset(fine_face)]
                            rows = [self.id[p] for p in flat]
                            g = gradients(self.pts[rows])
                        coef = -(g @ A)
                        j = self.id[m]
                        self.faces.append((self.id[x], j, A, rows, -coef))
                        self.pieces.append((self.id[x], j, np.linalg.norm(A), np.linalg.norm(polygon_area([P(p) for p in face]))))
                        for c in range(4):
                            K[self.id[x], rows[c]] += coef[c]
                            K[j, rows[c]] -= coef[c]

    def prolongation(self):
        N = len(self.id)
        reg = [i for i in range(N) if i not in self.links]
        col = {i: c for c, i in enumerate(reg)}
        P = np.zeros((N, len(reg)))
        for i in reg:
            P[i, col[i]] = 1.0
        for i, par in self.links.items():
            for j, w in par.items():
                P[i, col[j]] += w
        return P, reg


def galerkin(mesh):
    """P1 stiffness: K_ij = vol grad N_i . grad N_j"""
    N = len(mesh.id)
    K = np.zeros((N, N))
    for lat, _, _ in mesh.elems:
        ids = [mesh.id[p] for p in lat]
        X = mesh.pts[ids]
        g = gradients(X)
        K[np.ix_(ids, ids)] += abs(signed_volume(X)) * g @ g.T
    return K


def solve(mesh, variant, u_exact, f, side='coarse'):
    K, V = mesh.assemble(variant.endswith('+if'), side)
    ue = np.array([u_exact(p) for p in mesh.pts])
    b = V * np.array([f(p) for p in mesh.pts])
    bnd = mesh.boundary
    if variant.startswith('free'):
        free = ~bnd
        u = ue.copy()
        u[free] = np.linalg.solve(K[np.ix_(free, free)], b[free] - K[np.ix_(free, bnd)] @ ue[bnd])
        return u, ue
    P, reg = mesh.prolongation()
    regb = bnd[reg]
    Pf, Pb = P[:, ~regb], P[:, regb]
    ur = ue[reg].copy()
    ur[~regb] = np.linalg.solve(Pf.T @ K @ Pf, Pf.T @ (b - K @ (Pb @ ue[reg][regb])))
    return P @ ur, ue


def patch_residual(mesh, variant, side='coarse'):
    lin = lambda p: 1.0 + 2.0 * p[0] + 3.0 * p[1] - p[2]
    K, _ = mesh.assemble(variant.endswith('+if'), side)
    r = K @ np.array([lin(p) for p in mesh.pts])
    if variant.startswith('free'):
        return np.abs(r[~mesh.boundary]).max()
    P, reg = mesh.prolongation()
    return np.abs((P.T @ r)[~mesh.boundary[reg]]).max()


def write_mfem(mesh, path):
    """The coarse mesh (MFEM v1.0, tetrahedra), node order as the reference uses it"""
    verts = sorted({p for lat in mesh.coarse for p in lat})
    vid = {p: i for i, p in enumerate(verts)}
    with open(path, 'w') as fh:
        fh.write('MFEM mesh v1.0\n\ndimension\n3\n\nelements\n%d\n' % len(mesh.coarse))
        for lat in mesh.coarse:
            fh.write('1 4 %s\n' % ' '.join(str(vid[p]) for p in lat))
        fh.write('\nboundary\n0\n\nvertices\n%d\n3\n' % len(verts))
        for p in verts:
            fh.write('%.17g %.17g %.17g\n' % tuple(mesh.coarse_vertex(p)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--n', type=int, nargs='+', default=[4, 8, 12])
    ap.add_argument('--distort', type=float, default=0.15)
    ap.add_argument('--grad', choices=['coarse', 'fine'], default='coarse')
    ap.add_argument('--write', nargs=2, metavar=('N', 'PATH'), help='write the coarse mesh of n = N and stop')
    a = ap.parse_args()
    if a.write:
        write_mfem(Mesh(int(a.write[0]), distort=a.distort), a.write[1])
        return
    variants = ['free', 'free+if', 'tied', 'tied+if']
    u = lambda p: np.sin(np.pi * p[0]) * np.sin(np.pi * p[1]) * np.sin(np.pi * p[2])
    f = lambda p: 3 * np.pi ** 2 * u(p)
    m = Mesh(a.n[0], distort=a.distort)
    print('n=%d: %d tets (%d refined coarse), %d nodes, %d hanging, %d split faces'
          % (a.n[0], len(m.elems), len(m.refined), len(m.id), len(m.links), len(m.split)))
    Kc, _ = m.assemble(False)
    print('  CVFEM K - P1 stiffness: %.1e (relative)' % (np.abs(Kc - galerkin(m)).max() / np.abs(Kc).max()))
    Ki, _ = m.assemble(True, a.grad)
    areas = np.array([(pa / fa) for _, _, pa, fa in m.pieces])
    print('  pieces: %d, area / face area min %.6f max %.6f (pairs of pieces x->m sum to 1/8)' % (len(m.pieces), areas.min(), areas.max()))
    P, reg = m.prolongation()
    print('  |P^T (K_if - K) P| / |P^T K P| = %.1e' % (np.abs(P.T @ (Ki - Kc) @ P).max() / np.abs(P.T @ Kc @ P).max()))
    for v in variants:
        print('  %-8s patch residual %.2e' % (v, patch_residual(m, v, a.grad)))
    errs = {v: [] for v in variants}
    for n in a.n:
        m = Mesh(n, distort=a.distort)
        line = 'n=%-3d tets %6d nodes %5d hanging %4d' % (n, len(m.elems), len(m.id), len(m.links))
        for v in variants:
            uh, ue = solve(m, v, u, f, a.grad)
            errs[v].append(np.abs(uh - ue).max())
            line += '  %s %.6e' % (v, errs[v][-1])
        print(line)
    for v in variants:
        r = [np.log(errs[v][i] / errs[v][i + 1]) / np.log(a.n[i + 1] / a.n[i]) for i in range(len(a.n) - 1)]
        print('  %-8s rates %s' % (v, ' '.join('%.2f' % x for x in r)))


if __name__ == '__main__':
    main()
