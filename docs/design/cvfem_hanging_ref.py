"""Vertex-centred CVFEM diffusion on hexahedra with one level of 2:1 refinement: reference for
hanging-node treatments before any GPU code.

Unit cube, n^3 coarse cells; the cells of an interior box are split into 8. Element fluxes are
the usual CVFEM ones: 12 sub-control surfaces (SCS) per hex, flux -grad(u).n A with the
trilinear gradient at the SCS point (MARS's shifted points at edge midpoints, or the SCS
centres). Element faces lie inside control volumes, except on a face where a coarse cell meets
four fine cells: there the coarse side belongs to the coarse corners' control volumes and the
fine side to the fine nodes' (corner, edge midpoints, face centre). Those pieces of the face
carry no element flux; this script adds them as interface fluxes.

Variants (each solves -lap u = f with Dirichlet data on the cube boundary):
  free      hanging nodes are unknowns with their own CV equations, no interface flux
            (what the MARS CVFEM AMR drivers do today)
  free+if   the same plus interface fluxes
  tied      hanging nodes constrained to their parents (u = P u_r), rows summed with P^T,
            no interface flux
  tied+if   constrained plus interface fluxes
Checks: patch test (linear u: residual of the exact interpolant at free rows), global
conservation (sum of all CV residuals of any field is zero), nodal error and its rate for a
smooth solution.
"""
import itertools
import sys

import numpy as np

CORNERS = [(bx, by, bz) for bz in (0, 1) for by in (0, 1) for bx in (0, 1)]
# The 12 corner pairs that differ in one direction: the SCS between their sub-volumes
PAIRS = [(a, b, d) for a in range(8) for b in range(8) for d in range(3)
         if a < b and sum(CORNERS[a][k] != CORNERS[b][k] for k in range(3)) == 1 and CORNERS[a][d] != CORNERS[b][d]]


def ref_grad(xi):
    """Reference gradients (in [0,1]^3) of the 8 trilinear shape functions."""
    g = np.zeros((8, 3))
    for c, b in enumerate(CORNERS):
        f = [xi[k] if b[k] else 1 - xi[k] for k in range(3)]
        df = [1.0 if b[k] else -1.0 for k in range(3)]
        g[c] = [df[0] * f[1] * f[2], f[0] * df[1] * f[2], f[0] * f[1] * df[2]]
    return g


def trilinear(corners, xi):
    x = np.zeros(3)
    for c, b in enumerate(CORNERS):
        x += np.prod([xi[k] if b[k] else 1 - xi[k] for k in range(3)]) * np.asarray(corners[c])
    return x


def phys_grad(corners, xi):
    """Physical gradients of the shape functions: J^-T times the reference ones."""
    g = ref_grad(xi)
    J = np.asarray(corners).T @ g          # J[i][j] = dx_i / dxi_j
    return g @ np.linalg.inv(J)


def quad_area(p00, p10, p11, p01):
    """Area vector of the bilinear quad p00-p10-p11-p01 (exact: half the diagonals' cross product)."""
    return 0.5 * np.cross(p11 - p00, p01 - p10)


class Mesh:
    def __init__(self, n, box, shifted, distort=0.0):
        self.n, self.shifted, self.distort = n, shifted, distort
        L = 2 * n                                    # fine lattice: coarse vertices at even indices
        self.h = 1.0 / L
        if isinstance(box[0], float):
            # by the physical centroid of the coarse cell, as the GPU driver marks
            def centroid(c):
                return np.mean([self.coarse_vertex(tuple(2 * c[k] + 2 * b[k] for k in range(3))) for b in CORNERS], axis=0)
            refined = {c for c in itertools.product(range(n), repeat=3) if all(box[0] < x < box[1] for x in centroid(c))}
        else:
            refined = {c for c in itertools.product(range(n), repeat=3) if all(box[0] <= c[k] < box[1] for k in range(3))}
        self.cells = []                              # (origin on the lattice, size in lattice units, coarse index)
        for c in itertools.product(range(n), repeat=3):
            o = tuple(2 * c[k] for k in range(3))
            if c in refined:
                for s in itertools.product((0, 1), repeat=3):
                    self.cells.append((tuple(o[k] + s[k] for k in range(3)), 1, c))
            else:
                self.cells.append((o, 2, c))
        self.refined = refined
        self.id = {}
        for o, s, _ in self.cells:
            for b in CORNERS:
                p = tuple(o[k] + s * b[k] for k in range(3))
                self.id.setdefault(p, len(self.id))
        # Coarse vertices are moved by a smooth map; every other node sits where its coarse
        # cell's trilinear map puts it, as red refinement places new nodes.
        self.pts = np.zeros((len(self.id), 3))
        for p, i in self.id.items():
            c = tuple(min(p[k] // 2, n - 1) for k in range(3))
            corners = [self.coarse_vertex(tuple(2 * c[k] + 2 * b[k] for k in range(3))) for b in CORNERS]
            xi = [(p[k] - 2 * c[k]) / 2.0 for k in range(3)]
            self.pts[i] = trilinear(corners, xi)
        self.boundary = np.array([any(q == 0 or q == L for q in p) for p in sorted(self.id, key=self.id.get)])
        self._hanging()

    def coarse_vertex(self, p):
        x = np.array(p, float) * self.h
        # Vanishes on the cube's faces, so they stay planar (the GPU driver finds them by coordinate).
        a = self.distort
        s = np.sin(np.pi * x)
        s2 = np.sin(2 * np.pi * x)
        return x + a * s[0] * s[1] * s[2] * np.array([1.0, 0.7, -0.5]) + \
            0.5 * a * np.array([s2[1] * s[0] * s[2], s[0] * s2[2] * s[1], s2[0] * s[1] * s[2]])

    def _hanging(self):
        """Nodes inside a face or edge of a coarse cell: their parents and weights."""
        links = {}
        for o, s, _ in self.cells:
            if s != 2:
                continue
            for b in itertools.product((0, 1, 2), repeat=3):
                if b.count(1) == 0 or b.count(1) == 3:
                    continue
                p = tuple(o[k] + b[k] for k in range(3))
                if p not in self.id:
                    continue
                free = [k for k in range(3) if b[k] == 1]
                par = []
                for t in itertools.product((0, 2), repeat=len(free)):
                    q = list(p)
                    for k, v in zip(free, t):
                        q[k] = o[k] + v
                    par.append(self.id[tuple(q)])
                links[self.id[p]] = {j: 1.0 / len(par) for j in par}
        self.links = links

    def corner_ids(self, o, s):
        return [self.id[tuple(o[k] + s * b[k] for k in range(3))] for b in CORNERS]

    def assemble(self, interface, grad_side='coarse'):
        """Flux operator K (outflow per CV, linear in u) and CV volumes V."""
        N = len(self.id)
        K = np.zeros((N, N))
        V = np.zeros(N)
        self.faces = []                              # (L, R, area L->R, element nodes, grad N . area)
        q = 0.5 if self.shifted else 0.25
        for o, s, _ in self.cells:
            ids = self.corner_ids(o, s)
            X = [self.pts[i] for i in ids]
            for c, b in enumerate(CORNERS):    # sub-volume of corner c: 2x2x2 Gauss on its octant
                for gp in itertools.product((0.2113248654051871, 0.7886751345948129), repeat=3):
                    xi = [0.5 * (b[k] + gp[k]) for k in range(3)]
                    V[ids[c]] += abs(np.linalg.det(np.asarray(X).T @ ref_grad(xi))) / 64.0
            for a, b, d in PAIRS:
                xi = np.zeros(3)
                xi[d] = 0.5
                t = [k for k in range(3) if k != d]
                for k in t:
                    xi[k] = 0.5 + (q if CORNERS[a][k] else -q)
                # the SCS: plane xi_d = 1/2 over the quadrant of a's other two bits
                lo = [0.5 * CORNERS[a][k] for k in t]
                pts = []
                for u, v in ((0, 0), (1, 0), (1, 1), (0, 1)):
                    r = [0.5] * 3
                    r[t[0]] = lo[0] + 0.5 * u
                    r[t[1]] = lo[1] + 0.5 * v
                    pts.append(trilinear(X, r))
                A = quad_area(*pts)
                e = trilinear(X, [1.0 if k == d else 0.5 for k in range(3)]) - trilinear(X, [0.0 if k == d else 0.5 for k in range(3)])
                if A @ e < 0:
                    A = -A                           # oriented from a (xi_d = 0 side) to b
                g = phys_grad(X, xi)
                coef = -(g @ A)
                self.faces.append((ids[a], ids[b], A, ids, -coef))
                for c in range(8):
                    K[ids[a], ids[c]] += coef[c]
                    K[ids[b], ids[c]] -= coef[c]
        if interface:
            self._interface(K, grad_side)
        return K, V

    def _interface(self, K, grad_side):
        """Fluxes on the pieces of each coarse/fine face that separate different CVs."""
        for o, s, cc in self.cells:
            if s != 2:
                continue
            Xc = [self.pts[i] for i in self.corner_ids(o, 2)]
            for d in range(3):
                for side in (0, 1):
                    nb = list(cc)
                    nb[d] += 1 if side else -1
                    if tuple(nb) not in self.refined:
                        continue
                    t = [k for k in range(3) if k != d]
                    for qa in itertools.product((0, 1), repeat=2):      # quarter at coarse corner a
                        dl = [1 - 2 * v for v in qa]                    # from a towards the face centre
                        pa = list(o)
                        pa[d] = o[d] + 2 * side
                        for k, v in zip(t, qa):
                            pa[k] = o[k] + 2 * v
                        a = self.id[tuple(pa)]
                        for sb in itertools.product((0, 1), repeat=2):  # sixteenth inside the quarter
                            pj = list(pa)
                            for k, dk, w in zip(t, dl, sb):
                                pj[k] = pa[k] + dk * w
                            j = self.id[tuple(pj)]
                            if j == a:
                                continue
                            # the piece in the coarse cell's reference coordinates
                            iv = [sorted((v + dk * 0.25 * w, v + dk * 0.25 * (w + 1))) for v, dk, w in zip(qa, dl, sb)]
                            corners = []
                            for u, v in ((0, 0), (1, 0), (1, 1), (0, 1)):
                                r = [0.0] * 3
                                r[d] = float(side)
                                r[t[0]] = iv[0][u]
                                r[t[1]] = iv[1][v]
                                corners.append(trilinear(Xc, r))
                            A = quad_area(*corners)
                            ctr = [0.0] * 3
                            ctr[d] = float(side)
                            ctr[t[0]] = 0.5 * sum(iv[0])
                            ctr[t[1]] = 0.5 * sum(iv[1])
                            e = trilinear(Xc, [1.0 if k == d else ctr[k] for k in range(3)]) - \
                                trilinear(Xc, [0.0 if k == d else ctr[k] for k in range(3)])
                            if (A @ e) * (1 if side else -1) < 0:
                                A = -A                       # outward from the coarse cell
                            rows = []
                            if grad_side in ('coarse', 'avg'):
                                rows.append((self.corner_ids(o, 2), phys_grad(Xc, ctr)))
                            if grad_side in ('fine', 'avg'):
                                xn = list(ctr)
                                xn[d] = 0.0 if side else 1.0          # the same point in the neighbour's coordinates
                                fo = [2 * nb[k] + min(int(2 * xn[k]), 1) for k in range(3)]
                                fo[d] = 2 * nb[d] + (0 if side else 1)
                                xf = [2 * xn[k] - (fo[k] - 2 * nb[k]) for k in range(3)]
                                fids = self.corner_ids(tuple(fo), 1)
                                rows.append((fids, phys_grad([self.pts[i] for i in fids], xf)))
                            self.faces.append((a, j, A, rows[0][0], rows[0][1] @ A))
                            for ids, g in rows:
                                coef = -(g @ A) / len(rows)
                                for c in range(8):
                                    K[a, ids[c]] += coef[c]
                                    K[j, ids[c]] -= coef[c]

    def prolongation(self):
        """u = P u_r: regular nodes keep their value, hanging nodes take their parents' mean."""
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


def solve(mesh, variant, u_exact, f, side='coarse'):
    interface = variant.endswith('+if')
    K, V = mesh.assemble(interface, side)
    ue = np.array([u_exact(p) for p in mesh.pts])
    b = V * np.array([f(p) for p in mesh.pts])
    bnd = mesh.boundary
    if variant.startswith('free'):
        free = ~bnd
        A = K[np.ix_(free, free)]
        rhs = b[free] - K[np.ix_(free, bnd)] @ ue[bnd]
        u = ue.copy()
        u[free] = np.linalg.solve(A, rhs)
        patch_rows = np.where(free)[0]
    else:
        P, reg = mesh.prolongation()
        regb = bnd[reg]
        Pf, Pb = P[:, ~regb], P[:, regb]
        A = Pf.T @ K @ Pf
        rhs = Pf.T @ (b - K @ (Pb @ ue[reg][regb]))
        ur = ue[reg].copy()
        ur[~regb] = np.linalg.solve(A, rhs)
        u = P @ ur
        patch_rows = None
    return u, ue, K, V, patch_rows


def patch_residual(mesh, variant, side='coarse'):
    lin = lambda p: 1.0 + 2.0 * p[0] + 3.0 * p[1] - p[2]
    interface = variant.endswith('+if')
    K, _ = mesh.assemble(interface, side)
    ue = np.array([lin(p) for p in mesh.pts])
    r = K @ ue
    if variant.startswith('free'):
        return np.abs(r[~mesh.boundary]).max()
    P, reg = mesh.prolongation()
    rr = P.T @ r
    return np.abs(rr[~mesh.boundary[reg]]).max()


MARS_TO_PY = [0, 1, 3, 2, 4, 5, 7, 6]   # MARS/MFEM Hex8 corner -> CORNERS index


def write_mfem(mesh, path):
    """The coarse mesh (before refinement) in MFEM's text format, Hex8 in MARS/MFEM corner order."""
    n = mesh.n
    vid = {}
    verts = []
    for c in itertools.product(range(n + 1), repeat=3):
        vid[c] = len(verts)
        verts.append(mesh.coarse_vertex(tuple(2 * k for k in c)))
    lines = ['MFEM mesh v1.0', '', 'dimension', '3', '', 'elements', str(n ** 3)]
    for c in itertools.product(range(n), repeat=3):
        ids = [vid[tuple(c[k] + CORNERS[MARS_TO_PY[m]][k] for k in range(3))] for m in range(8)]
        lines.append('1 5 ' + ' '.join(map(str, ids)))
    lines += ['', 'boundary', '0', '', 'vertices', str(len(verts)), '3']
    lines += ['%.17g %.17g %.17g' % tuple(v) for v in verts]
    open(path, 'w').write('\n'.join(lines) + '\n')


def gpu_reference(n, distort, path):
    """Expected values of mars_amr_cvfem_hanging on the mesh written to path: n^3 hexes, one refinement of
    the cells whose centroid lies in (1/4, 3/4)^3."""
    m = Mesh(n, (0.25, 0.75), True, distort)
    write_mfem(m, path)
    lin = lambda p: 1.0 + 2.0 * p[0] + 3.0 * p[1] - p[2]
    sine = lambda p: np.sin(np.pi * p[0]) * np.sin(np.pi * p[1]) * np.sin(np.pi * p[2])
    zero = lambda p: 0.0
    f = lambda p: 3 * np.pi ** 2 * sine(p)
    elements = len(m.cells)
    print('mesh %s: n=%d distort=%g elements=%d (refined %d) nodes=%d hanging=%d'
          % (path, n, distort, elements, len(m.refined), len(m.id), len(m.links)))
    for v in ('tied', 'tied+if'):
        el = np.abs(solve(m, v, lin, zero)[0] - np.array([lin(p) for p in m.pts])).max()
        es = np.abs(solve(m, v, sine, f)[0] - np.array([sine(p) for p in m.pts])).max()
        print('  %-8s linear max %.6e  sine max %.6e' % (v, el, es))


def main():
    if '--gpu-reference' in sys.argv:
        i = sys.argv.index('--gpu-reference')
        n, distort, path = int(sys.argv[i + 1]), float(sys.argv[i + 2]), sys.argv[i + 3]
        gpu_reference(n, distort, path)
        return
    shifted = '--centres' not in sys.argv
    distort = 0.15 if '--distort' in sys.argv else 0.0
    side = next((a.split('=')[1] for a in sys.argv if a.startswith('--grad=')), 'coarse')
    u = lambda p: np.sin(np.pi * p[0]) * np.sin(np.pi * p[1]) * np.sin(np.pi * p[2])
    f = lambda p: 3 * np.pi ** 2 * u(p)
    variants = ['free', 'free+if', 'tied', 'tied+if']
    print('integration points:', 'shifted (edge midpoints, as MARS)' if shifted else 'SCS centres',
          '| mesh:', 'distorted' if distort else 'axis-aligned', '| interface gradient:', side)
    m = Mesh(4, (1, 3), shifted, distort)
    print('n=4, refined box [1,3)^3: %d nodes, %d hanging' % (len(m.id), len(m.links)))
    for v in variants:
        K, _ = m.assemble(v.endswith('+if'), side)
        rnd = np.random.default_rng(0).standard_normal(len(m.id))
        print('  %-8s patch residual %.2e   sum of CV residuals (random u) %.1e'
              % (v, patch_residual(m, v, side), abs((K @ rnd).sum())))
    print('nodal max error, smooth solution (refined box = middle half of the cube):')
    errs = {v: [] for v in variants}
    ns = [4, 8, 12]
    for n in ns:
        m = Mesh(n, (n // 4, 3 * n // 4), shifted, distort)
        line = 'n=%-3d nodes %5d hanging %4d' % (n, len(m.id), len(m.links))
        for v in variants:
            uh, ue, _, _, _ = solve(m, v, u, f, side)
            e = np.abs(uh - ue).max()
            errs[v].append(e)
            line += '  %s %.3e' % (v, e)
        print(line)
    for v in variants:
        r = [np.log(errs[v][i] / errs[v][i + 1]) / np.log(ns[i + 1] / ns[i]) for i in range(len(ns) - 1)]
        print('  %-8s rates %s' % (v, ' '.join('%.2f' % x for x in r)))


if __name__ == '__main__':
    main()
