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
MARS_Q21_KERNEL void interface_first(Mesh m, const double* denominator, const double* r, double* z, double omega, const double* mass, const double* diag, double impedance)
{
    MARS_Q21_LOOP(k, 3 * m.n)
    {
        const int i = k % m.n;
        if (m.wall[i] || !mass[i]) { z[k]=0.; continue; }
        const double t = impedance * (1. - (mass[i]+diag[i])/denominator[i]);
        z[k]        = omega * m.mass[i] * r[k] / denominator[i] / (1. + t);
    }
}
MARS_Q21_KERNEL void interface_sweep(Mesh m,
                                          VelocityRows rows,
                                          const double* local_mass,
                                          const double* diagonal,
                                          const double* denominator,
                                          const double* r,
                                          const double* current,
                                          double* next,
                                          double alpha,
                                          double beta,
                                          bool second,
                                          bool last, double impedance, double boost, double* saved)
{
    MARS_Q21_LOOP(k, 3 * m.n)
    {
        const int i        = k % m.n;
        const double local = local_mass[i] + diagonal[i];
        if (m.wall[i] || !local)
        {
            next[k] = 0.;
            continue;
        }
        // The local share of M r is (local / denominator) M r. Dividing
        // by the local diagonal leaves the same scaled RHS on every copy.
        const double x        = current[k];
        const double rhs      = m.mass[i] * r[k] / denominator[i];
        const double action   = local_mass[i] * x + velocity_flux(m, rows, i, current + (k - i));
        const double previous = second ? 0. : next[k];
        const double t = impedance * (1. - local / denominator[i]);
        const double value    = x + alpha * ((rhs - action / local - t*x)/(1. + t)) + beta * (x - previous);
        // Add a diagonal correction without another graph application.
        next[k] = last ? (local / denominator[i]) * (value + boost * rhs) : value;
        if (last && saved) saved[k] = next[k];
    }
}
MARS_Q21_KERNEL void first_sweep(Mesh m, const double* denominator, const double* r, double* z, double omega)
{
    MARS_Q21_LOOP(k, 3 * m.n)
    {
        const int i = k % m.n;
        z[k]        = m.wall[i] ? 0. : omega * m.mass[i] * r[k] / denominator[i];
    }
}
MARS_Q21_KERNEL void local_velocity_sweep(Mesh m,
                                          VelocityRows rows,
                                          const double* local_mass,
                                          const double* diagonal,
                                          const double* denominator,
                                          const double* r,
                                          const double* current,
                                          double* next,
                                          double alpha,
                                          double beta,
                                          bool second,
                                          bool last)
{
    MARS_Q21_LOOP(k, 3 * m.n)
    {
        const int i        = k % m.n;
        const double local = local_mass[i] + diagonal[i];
        if (m.wall[i] || !local)
        {
            next[k] = 0.;
            continue;
        }
        // The local share of M r is (local / denominator) M r. Dividing
        // by the local diagonal leaves the same scaled RHS on every copy.
        const double x        = current[k];
        const double rhs      = m.mass[i] * r[k] / denominator[i];
        const double action   = local_mass[i] * x + velocity_flux(m, rows, i, current + (k - i));
        const double previous = second ? 0. : next[k];
        const double value    = x + alpha * (rhs - action / local) + beta * (x - previous);
        next[k]               = last ? (local / denominator[i]) * value : value;
    }
}
struct MomentumPC
{
    double interval=0.;
    double boost=0., impedance = 0.;
    Mesh m;
    const Exchange& exchange;
    Buffer<> conductance, diagonal, denominator, local_mass, work, directions;
    VelocityGraph graph;
    int local_sweeps = 0;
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
    void original_local(const double* r, double* z)
    {
        // Retain the four-step interval at degree four. Longer polynomials
        // target lower frequencies without increasing the exchange count.
        const double lo     = .12 * (4. / local_sweeps) * (4. / local_sweeps);
        const double center = 1. + lo / 2., half = 1. - lo / 2.;
        double alpha = 1. / center;
        // Alternate the two iterates so the last update always lands in z.
        double* current = local_sweeps % 2 ? z : work.p;
        double* next    = local_sweeps % 2 ? work.p : z;
        MARS_Q21_RUN(first_sweep, 3 * m.n, m, denominator.p, r, current, alpha);
        for (int j = 1; j < local_sweeps; ++j)
        {
            const double gamma = half * half * alpha * (j == 1 ? .5 : .25);
            alpha              = 1. / (center - gamma);
            MARS_Q21_RUN(local_velocity_sweep, 3 * m.n, m, graph.rows, local_mass.p, diagonal.p, denominator.p, r,
                         current, next, alpha, alpha * gamma, j == 1, j + 1 == local_sweeps);
            std::swap(current, next);
        }
    }
    void apply_local(const double* r, double* z, double* saved=nullptr)
    {
        if (!saved && !boost) return original_local(r,z);
        // Retain the four-step interval at degree four. Longer polynomials
        // target lower frequencies without increasing the exchange count.
        const double lo     = interval>0. ? interval : .12 * (4. / local_sweeps) * (4. / local_sweeps);
        const double center = 1. + lo / 2., half = 1. - lo / 2.;
        double alpha = 1. / center;
        // Alternate the two iterates so the last update always lands in z.
        double* current = local_sweeps % 2 ? z : work.p;
        double* next    = local_sweeps % 2 ? work.p : z;
        MARS_Q21_RUN(interface_first, 3 * m.n, m, denominator.p, r, current, alpha, local_mass.p, diagonal.p, impedance);
        for (int j = 1; j < local_sweeps; ++j)
        {
            const double gamma = half * half * alpha * (j == 1 ? .5 : .25);
            alpha              = 1. / (center - gamma);
            MARS_Q21_RUN(interface_sweep, 3 * m.n, m, graph.rows, local_mass.p, diagonal.p, denominator.p, r,
                         current, next, alpha, alpha * gamma, j == 1, j + 1 == local_sweeps, impedance, boost, saved);
            std::swap(current, next);
        }
    }
    void apply(const double* r, double* z)
    {
        if (local_sweeps)
        {
            apply_local(r, z);
            return exchange.assemble(z, 3, false);
        }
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
