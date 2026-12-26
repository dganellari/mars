#pragma once
#include "velocity_graph.hpp"

namespace mars::fem::q21
{
// The fixed mesh lets us reuse one normal conductance per Q2 panel.
// Only the preconditioner drops transverse derivatives and convection.
MARS_Q21_KERNEL void velocity_panels(Mesh m, double dt_nu, double* conductance, double* diagonal)
{
    MARS_Q21_LOOP(k, 54 * m.ne)
    {
        const int e = k / 54, d = k / 18 % 3, a = k / 9 % 2, b = k / 3 % 3, c = k % 3;
        const int* ids = m.v + 27 * e;
        int i = ids[index(3, d, a, b, c)], j = ids[index(3, d, a + 1, b, c)];

        double t[3];
        t[d]           = edge(a + 1);
        t[(d + 1) % 3] = .5 * (edge(b) + edge(b + 1));
        t[(d + 2) % 3] = .5 * (edge(c) + edge(c + 1));
        Metric g       = metric(m, e, t);
        // The adjacent Q2 nodes are half a reference cell apart.
        double w = 2. * dt_nu * (edge(b + 1) - edge(b)) * (edge(c + 1) - edge(c)) * dot(g.area[d], g.area[d]) / g.det;
        conductance[k] = w;
        add(diagonal + i, w);
        add(diagonal + j, w);
    }
}
MARS_Q21_KERNEL void sum_diagonal(int n, const double* mass, const double* diag, double* total)
{
    MARS_Q21_LOOP(i, n) total[i] = mass[i] + diag[i];
}
MARS_Q21_KERNEL void first_sweep(Mesh m, const double* denominator, const double* r, double* z, double omega)
{
    MARS_Q21_LOOP(k, 3 * m.n)
    {
        const int i = k % m.n;
        z[k]        = m.wall[i] ? 0. : omega * m.mass[i] * r[k] / denominator[i];
    }
}
struct MomentumPC
{
    Mesh m;
    const Exchange& exchange;
    Buffer<> conductance, diagonal, denominator, local_mass, work, directions;
    VelocityGraph graph;
    MomentumPC(Mesh mesh, int degree, const Exchange& ex)
        : m(mesh)
        , exchange(ex)
        , conductance(54 * m.ne)
        , diagonal(m.n)
        , denominator(m.n)
        , local_mass(m.n)
        , work(3 * m.n)
        , directions(3 * m.n * degree)
        , graph(m, conductance.p)
    {
    }
    void setup(double dt, double nu)
    {
        zero(diagonal.p, m.n);
        MARS_Q21_RUN(velocity_panels, 54 * m.ne, m, dt * nu, conductance.p, diagonal.p);
        MARS_Q21_RUN(sum_diagonal, m.n, m.n, local_mass.p, diagonal.p, denominator.p);
        exchange.assemble(denominator.p, 1, false);
        graph.setup(m);
    }
    void apply(const double* r, double* z)
    {
        // Four Chebyshev steps on [0.12,2] for the lumped mass plus graph diffusion.
        // Leave the slow modes to the outer GMRES iteration.
        for (int k = 0; k < 4; k++)
        {
            const double omega = 1. / (1.06 + .94 * std::cos(3.14159265358979323846 * (k + .5) / 4));
            if (!k)
                MARS_Q21_RUN(first_sweep, 3 * m.n, m, denominator.p, r, work.p, omega);
            else
            {
                double* next = (k % 2) ? z : work.p;
                MARS_Q21_RUN(gather_velocity, 3 * m.n, m, graph.rows, local_mass.p, diagonal.p, denominator.p, r,
                             (k % 2) ? work.p : z, next, omega);
                exchange.assemble(next, 3, false);
            }
        }
    }
};
} // namespace mars::fem::q21
