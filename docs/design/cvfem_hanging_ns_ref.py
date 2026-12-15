"""Incompressible Navier-Stokes with vertex-centred CVFEM on hexahedra or tetrahedra with hanging nodes:
reference for fem/mars_navier_stokes.hpp on red-refined meshes.

The scheme is NavierStokes's with BDF1 (h = dt / rho, rho = 1):
  predictor   u*  = u + dt M^-1 [ N(F) + P^T (V f) ] + dt Q M^-1 D^T p
  viscous     (M/dt + nu K) u** = M u* / dt                        (u = 0 on the boundary)
  projection  K phi = -D_F F** / dt,  F** = F(u**, p)              (p = 0 at the origin)
  corrector   F = F** - h (grad phi . A),  u = u** + h Q M^-1 D^T phi,  p += phi
with the Rhie-Chow face flux F = A.(u_L + u_R)/2 - h [ (grad p . A) + A.(g_L + g_R)/2 ],
g = Q M^-1 D^T p (0 where u is prescribed, as in the predictor), (D^T p)_L = (D^T p)_R += (p_L - p_R)/2 A,
and the skew-symmetric advection N
(L gets -F q_R/2, R gets +F q_L/2). The faces are the 12 SCS per hex (6 per tet) and, with
interface fluxes, the pieces of each coarse/fine face (cvfem_hanging_ref.py, cvfem_hanging_tet_ref.py).
On tets the diffusion pieces cancel after P^T, but the face values of the flux do not. Tied: hanging values
come from their parents (u = P u_r) and rows are summed with P^T; free: hanging nodes are
unknowns. Without the Rhie-Chow terms the pressure checkerboard is free and the pressure drifts.

Test: steady forced flow on the unit cube, u = curl(psi, 0, psi) with psi = S(x)^2 S(y)^2 S(z)^2
(scaled by U_AMP), p = P_AMP C(x) C(y) C(z), S = sin(pi t), C = cos(pi t). u is divergence free
and zero on the whole boundary. At steady state phi = 0, so the result is the spatial error of
the stabilized discretization; D_F F = 0 is the mass balance of every (merged) control volume.
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cvfem_hanging_ref as ref  # noqa: E402
import cvfem_hanging_tet_ref as tet  # noqa: E402

PI = np.pi


# 1D factors (value, first, second derivative) of psi = S(x)^2 S(y)^2 S(z)^2 and its derivatives
def _f(kind, t):
    s, c = np.sin(PI * t), np.cos(PI * t)
    s2, c2 = np.sin(2 * PI * t), np.cos(2 * PI * t)
    if kind == 'SS':                      # S^2
        return s * s, PI * s2, 2 * PI * PI * c2
    if kind == 'T':                       # S^2 '  / pi = sin(2 pi t)
        return s2, 2 * PI * c2, -4 * PI * PI * s2
    raise ValueError(kind)


# u = curl(psi, 0, psi) = (psi_y, psi_z - psi_x, -psi_y): divergence free and zero on the boundary.
# Each component is a sum of terms coef * f(x) g(y) h(z).
U_AMP = 0.25                              # max |u| about 1
U_TERMS = [
    [(U_AMP * PI, ('SS', 'T', 'SS'))],
    [(U_AMP * PI, ('SS', 'SS', 'T')), (-U_AMP * PI, ('T', 'SS', 'SS'))],
    [(-U_AMP * PI, ('SS', 'T', 'SS'))],
]
P_AMP = 0.5


def _component(terms, x):
    """value, gradient, laplacian of one component"""
    v = np.zeros(x.shape[:-1])
    g = np.zeros(x.shape)
    lap = np.zeros(x.shape[:-1])
    for coef, kinds in terms:
        f = [_f(k, x[..., a]) for a, k in enumerate(kinds)]
        v += coef * f[0][0] * f[1][0] * f[2][0]
        for a in range(3):
            d1 = [f[b][1] if b == a else f[b][0] for b in range(3)]
            d2 = [f[b][2] if b == a else f[b][0] for b in range(3)]
            g[..., a] += coef * d1[0] * d1[1] * d1[2]
            lap += coef * d2[0] * d2[1] * d2[2]
    return v, g, lap


def exact(x):
    u = np.stack([_component(t, x)[0] for t in U_TERMS], -1)
    c = np.cos(PI * x)
    return u, P_AMP * c[..., 0] * c[..., 1] * c[..., 2]


def forcing(x, nu):
    """f = (u.grad)u + grad p - nu lap u"""
    comps = [_component(t, x) for t in U_TERMS]
    u = np.stack([c[0] for c in comps], -1)
    c, s = np.cos(PI * x), np.sin(PI * x)
    gp = -PI * P_AMP * np.stack([s[..., 0] * c[..., 1] * c[..., 2], c[..., 0] * s[..., 1] * c[..., 2],
                                 c[..., 0] * c[..., 1] * s[..., 2]], -1)
    return np.stack([np.sum(u * comps[i][1], -1) + gp[..., i] - nu * comps[i][2] for i in range(3)], -1)


def check_forcing():
    rng = np.random.default_rng(1)
    x = rng.uniform(0.1, 0.9, (20, 3))
    nu, h = 0.37, 1e-4
    u, _ = exact(x)
    f = np.zeros_like(x)
    for k in range(3):
        e = np.zeros(3)
        e[k] = h
        up, pp = exact(x + e)
        um, pm = exact(x - e)
        u0, _ = exact(x)
        f += u[:, k:k + 1] * (up - um) / (2 * h) - nu * (up - 2 * u0 + um) / h ** 2
        f[:, k] += (pp - pm) / (2 * h)
    return np.abs(f - forcing(x, nu)).max()


class Ops:
    """The operators of fem/mars_navier_stokes.hpp on the faces of the mesh (SCS and, with
    interface fluxes, split-face pieces). Everything acts on full node vectors; rows of the
    tied DOFs are P^T of them."""

    def __init__(self, mesh, variant):
        self.mesh = mesh
        interface = variant.endswith('+if')
        self.K, self.V = mesh.assemble(interface, 'coarse')
        L, R, A, ids, gA = zip(*mesh.faces)
        self.L, self.R, self.A = np.array(L), np.array(R), np.array(A)
        self.ids, self.gA = np.array(ids), np.array(gA)
        N = len(mesh.id)
        if variant.startswith('tied'):
            self.P, self.reg = mesh.prolongation()
        else:
            self.P, self.reg = np.eye(N), list(range(N))
        self.M = self.P.T @ self.V

    def scatter(self, fL, fR, width):
        out = np.zeros((len(self.mesh.id), width))
        np.add.at(out, self.L, fL)
        np.add.at(out, self.R, fR)
        return out

    def dT(self, p):
        """D^T p: (p_L - p_R) / 2 A_f to both ends of every face (~ -grad p times the volume)."""
        t = 0.5 * (p[self.L] - p[self.R])[:, None] * self.A
        return self.scatter(t, t, 3)

    def g(self, p):
        """Q M^-1 D^T p at the DOFs, prolonged; Q zeroes it where u is prescribed (the boundary here)"""
        gd = (self.P.T @ self.dT(p)) / self.M[:, None]
        gd[self.mesh.boundary[self.reg]] = 0
        return self.P @ gd

    def compact(self, p):
        """(grad p . A) per face with the element gradient"""
        return np.sum(self.gA * p[self.ids], 1)

    def flux(self, u, p, h):
        """F = A . (u_L + u_R) / 2 - h [ (grad p . A) + A . (g_L + g_R) / 2 ]"""
        gp = self.g(p)
        return np.einsum('fk,fk->f', 0.5 * (u[self.L] + u[self.R]), self.A) - \
            h * (self.compact(p) + np.einsum('fk,fk->f', 0.5 * (gp[self.L] + gp[self.R]), self.A))

    def div(self, F):
        return self.scatter(F[:, None], -F[:, None], 1)[:, 0]

    def adv(self, F, q):
        """Skew-symmetric advection: L gets -F q_R / 2, R gets +F q_L / 2"""
        m = F[:, None]
        return self.scatter(-0.5 * m * q[self.R], 0.5 * m * q[self.L], q.shape[1])


def run(mesh, variant, nu, dt, max_steps, tol, log=False):
    """BDF1 steps of the scheme above until max(|u^{n+1} - u^n|, |phi|) < tol."""
    op = Ops(mesh, variant)
    P, reg, M = op.P, op.reg, op.M
    ue, pe = exact(mesh.pts)
    fixed = mesh.boundary[reg]
    free = ~fixed
    Kr = P.T @ op.K @ P
    pin = int(np.argmin(np.linalg.norm(mesh.pts[reg], axis=1)))    # p = 0 at the origin
    pe = pe - pe[reg][pin]
    Av = np.diag(M / dt) + nu * Kr
    Avi = np.linalg.inv(Av[np.ix_(free, free)])
    keep = np.ones(len(reg), bool)
    keep[pin] = False
    Kpi = np.linalg.inv(Kr[np.ix_(keep, keep)])
    src = P.T @ (op.V[:, None] * forcing(mesh.pts, nu))
    h = dt

    u = np.zeros((len(reg), 3))                  # u = 0 on the boundary, as the exact solution
    p = np.zeros(len(reg))
    F = np.zeros(len(op.L))
    for step in range(1, max_steps + 1):
        a = P.T @ op.adv(F, P @ u) + src
        gp = (P.T @ op.dT(P @ p)) / M[:, None]
        us = u + dt * a / M[:, None] + dt * gp
        uss = np.zeros_like(u)
        for k in range(3):
            uss[free, k] = Avi @ ((M / dt) * us[:, k])[free]
        Fss = op.flux(P @ uss, P @ p, h)
        d = P.T @ op.div(Fss)
        phi = np.zeros(len(reg))
        phi[keep] = Kpi @ (-d[keep] / dt)
        F = Fss - h * op.compact(P @ phi)
        un = uss + h * (P.T @ op.dT(P @ phi)) / M[:, None]
        un[fixed] = 0
        change = max(np.abs(un - u).max(), np.abs(phi).max())
        u, p = un, p + phi
        if log and step % 100 == 0:
            print(f'  step {step} change {change:.3e}')
        if change < tol:
            break
    # errors at the DOF nodes (as the GPU driver reports them) and at all nodes; continuity per unit volume
    res = {
        'steps': step, 'change': change,
        'u_err': np.abs(u - ue[reg]).max(), 'p_err': np.abs(p - pe[reg]).max(),
        'u_err_all': np.abs(P @ u - ue).max(), 'p_err_all': np.abs(P @ p - pe).max(),
        'mass': np.abs((P.T @ op.div(F)) / M)[keep].max(),
    }
    hang = np.array(sorted(mesh.links))
    res['mass_fine_cv'] = np.abs(op.div(F)[hang]).max() if len(hang) else 0.0
    return res, u, p, reg


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--n', type=int, nargs='+', default=[4, 8])
    ap.add_argument('--variants', nargs='+', default=['free', 'tied', 'tied+if'])
    ap.add_argument('--nu', type=float, default=0.1)
    ap.add_argument('--dt', type=float, default=0.01)
    ap.add_argument('--distort', type=float, default=0.15)
    ap.add_argument('--steps', type=int, default=5000)
    ap.add_argument('--tol', type=float, default=1e-11)
    ap.add_argument('--uniform', action='store_true', help='no refinement (control)')
    ap.add_argument('--element', choices=['hex', 'tet'], default='hex')
    a = ap.parse_args()
    print(f'forcing vs finite differences: {check_forcing():.2e}')
    box = (2.0, 1.0) if a.uniform else (0.25, 0.75)
    for n in a.n:
        mesh = ref.Mesh(n, box, True, a.distort) if a.element == 'hex' else tet.Mesh(n, box, a.distort)
        for v in a.variants:
            r, *_ = run(mesh, v, a.nu, a.dt, a.steps, a.tol)
            print(f'n={n:2d} {v:8s} nodes={len(mesh.id)} hanging={len(mesh.links)} split={len(getattr(mesh, "split", []))} '
                  f'steps={r["steps"]} '
                  f'change={r["change"]:.1e} u_err={r["u_err"]:.9e} p_err={r["p_err"]:.9e} '
                  f'u_err_all={r["u_err_all"]:.4e} p_err_all={r["p_err_all"]:.4e} '
                  f'continuity={r["mass"]:.1e} mass_fine_cv={r["mass_fine_cv"]:.1e}')


if __name__ == '__main__':
    main()
