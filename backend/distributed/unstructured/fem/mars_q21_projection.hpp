#pragma once
#include "mars_projection_flow.hpp"
#include "q21/halo.hpp"
#include "q21/gmres.hpp"
#include "q21/momentum_pc.hpp"
#include "q21/convection.hpp"
#include "q21/pressure_geometry.hpp"

namespace mars::fem::q21
{
MARS_Q21_KERNEL void inv_mass(Mesh m, double* v)
{
    MARS_Q21_LOOP(i, 3 * m.n) v[i] = m.wall[i % m.n] ? 0. : v[i] / m.mass[i % m.n];
}
MARS_Q21_KERNEL void momentum(Mesh m, const double* u, double* y, double dt)
{
    MARS_Q21_LOOP(i, 3 * m.n) y[i] = m.wall[i % m.n] ? 0. : u[i] + dt * y[i] / m.mass[i % m.n];
}
MARS_Q21_KERNEL void predictor_rhs(Mesh m, const double* u, const double* g, double* y, double dt)
{
    MARS_Q21_LOOP(i, 3 * m.n) y[i] = m.wall[i % m.n] ? 0. : u[i] - dt * g[i] - y[i];
}
MARS_Q21_KERNEL void combine(int n, double* x, const double* a, double factor)
{
    MARS_Q21_LOOP(i, n) x[i] += factor * a[i];
}

// Fixed trilinear hexes, prescribed velocity on the entire boundary.
// The pressure is kinematic. Only its increment has zero volume mean.
class Projection
{
    friend class Stepper;
    Mesh m;
    const Exchange& exchange;
    double dt, nu;
    Buffer<> g, impulse, rhs;
    GMRES solver;
    FixedDiffusion fixed;
    ConvectionCache transport;
    PressureGeometry geometry;
    PressurePC pc;
    MomentumPC velocity_pc;
    void grad(const double* q)
    {
        zero(g.p, g.n);
        MARS_Q21_RUN(stored_gradient, 27 * m.ne, m, q, geometry.grad.p, g.p);
        exchange.assemble(g.p, 3, false);
        MARS_Q21_RUN(inv_mass, g.n, m, g.p);
    }
    void project(double* u, double* q)
    {
        divergence(u, rhs.p);
        int* compatible = &solver.state.p->stop;
        solver.remove_mean(m.m, rhs.p, nullptr, compatible);
        if (scalar(compatible) != 1) throw SolveFailure("incompatible boundary flux");
        // D M_free^{-1} G impulse = D u*. Never replace this action by the surrogate.
        solver.solve(
            m.m, rhs.p, impulse.p,
            [&](const double* x, double* y)
            {
                grad(x);
                divergence(g.p, y);
            },
            m.weight, pc);
        pressure_iterations = solver.iterations;
        grad(impulse.p);
        MARS_Q21_RUN(combine, 3 * m.n, 3 * m.n, u, g.p, -1.);
        if (q) MARS_Q21_RUN(combine, m.m, m.m, q, impulse.p, 1. / dt);
    }

public:
    int momentum_iterations = 0, pressure_iterations = 0;
    Projection(Mesh mesh, const Exchange& ex, double timestep, double viscosity)
        : m(mesh)
        , exchange(ex)
        , dt(timestep)
        , nu(viscosity)
        , g(3 * m.n)
        , impulse(m.m)
        , rhs(3 * m.n)
        , solver(3 * m.n, ex)
        , fixed(m)
        , transport(m)
        , geometry(m)
        , pc(m, restart, ex)
        , velocity_pc(m, restart, ex)
    {
        require(std::isfinite(dt) && dt > 0. && std::isfinite(nu) && nu >= 0.,
                "invalid timestep or kinematic viscosity");
        zero(m.mass, m.n);
        zero(m.weight, m.m);
        MARS_Q21_RUN(build_mass, 27 * m.ne, m);
        // Keep local volume contributions for the fused momentum sweeps.
#ifdef __CUDACC__
        check(cudaMemcpy(velocity_pc.local_mass.p, m.mass, m.n * sizeof(double), cudaMemcpyDeviceToDevice));
#else
        std::copy_n(m.mass, m.n, velocity_pc.local_mass.p);
#endif
        exchange.assemble(m.mass, 1, false);
        exchange.assemble(m.weight, 1, true);
        fixed.setup(m);
        geometry.setup(m);
        pc.setup();
        velocity_pc.setup(dt, nu);
    }
    void divergence(const double* u, double* y)
    {
        zero(y, m.m);
        MARS_Q21_RUN(stored_divergence, 36 * m.ne, m, field(u, m.n), geometry.div.p, y);
        exchange.assemble(y, 1, true);
    }
    // Collective. Use the same physical box on every rank. Cap the replicated
    // grid so its storage and the per-iteration reduction stay small.
    void set_pressure_box(PressureBox box)
    {
        const Vec a = box.lower, b = box.upper, length = b - a;
        const bool valid = box.cells > 0 && box.cells <= 32 && length.x > 0. && length.y > 0. && length.z > 0. &&
                           std::isfinite(length.x) && std::isfinite(length.y) && std::isfinite(length.z);
        double lo[8] = {double(valid), double(box.cells), a.x, a.y, a.z, b.x, b.y, b.z}, hi[8];
        require(MPI_Allreduce(lo, hi, 8, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD) == MPI_SUCCESS, "pressure box maximum");
        require(MPI_Allreduce(MPI_IN_PLACE, lo, 8, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD) == MPI_SUCCESS,
                "pressure box minimum");
        require(lo[0] == 1. && std::equal(lo, lo + 8, hi), "invalid or inconsistent pressure box");
        pc.set_box(box);
    }
    // With a box correction the sweeps are local. Otherwise each extra sweep exchanges shared rows.
    void set_pressure_sweeps(int count)
    {
        require(count > 0, "pressure preconditioning needs at least one sweep");
        pc.sweeps = count;
    }
    // Enable on every rank. Only the last local sweep exchanges shared velocities.
    void set_local_momentum_sweeps(int count)
    {
        require(count >= 2, "local momentum preconditioning needs at least two sweeps");
        velocity_pc.local_sweeps = count;
    }
    // Both solves use the same reduction order on every rank.
    void set_arnoldi_norm(ArnoldiNorm mode) { solver.parallel.norm = mode; }
    unsigned long long norm_retries() const { return solver.parallel.retries; }
    void start(double* u) { project(u, nullptr); }
    // The lift contains the next boundary velocity and zero on free nodes.
    // All inputs include current ghost values. Output must be a distinct vector.
    void advance(const double* u, double* q, const double* lift, double* next)
    {
        require(u != next && lift != next, "Q2 velocity output aliases input");
        transport.setup(m, u, fixed, nu);
        auto apply = [&](const double* x, double* y)
        {
            transport.apply(m, x, y, fixed, nu);
            exchange.assemble(y, 3, false);
            MARS_Q21_RUN(momentum, 3 * m.n, m, x, y, dt);
        };
        apply(lift, rhs.p);
        grad(q);
        MARS_Q21_RUN(predictor_rhs, 3 * m.n, m, u, g.p, rhs.p, dt);
        solver.solve(3 * m.n, rhs.p, next, apply, nullptr, velocity_pc);
        momentum_iterations = solver.iterations;
        MARS_Q21_RUN(combine, 3 * m.n, 3 * m.n, next, lift, 1.);
        project(next, q);
    }
};

// Borrow two velocity buffers. A successful step exchanges their roles without
// moving fields. Set the next boundary velocity on all copies before step().
class Stepper
{
    Projection& projection;
    Buffer<>*current, *next;
    Buffer<>& pressure_field;
    const Buffer<>& lift;

public:
    Stepper(Projection& solver, Buffer<>& u, Buffer<>& q, const Buffer<>& boundary, Buffer<>& work)
        : projection(solver)
        , current(&u)
        , next(&work)
        , pressure_field(q)
        , lift(boundary)
    {
        const int size = 3 * solver.m.n;
        int valid      = u.n == size && work.n == size && boundary.n == size && q.n == solver.m.m && u.p != work.p &&
                    u.p != boundary.p && work.p != boundary.p;
        if (MPI_Allreduce(MPI_IN_PLACE, &valid, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD) != MPI_SUCCESS || !valid)
            throw std::invalid_argument("Invalid Q2/Q1 field buffers");
    }
    Buffer<>& velocity() { return *current; }
    Buffer<>& pressure() { return pressure_field; }
    void start() { projection.start(current->p); }
    void startFromFields()
    {
        projection.exchange.synchronize(current->p, pressure_field.p);
        start();
    }
    bool step()
    {
        try
        {
            projection.advance(current->p, pressure_field.p, lift.p, next->p);
        }
        catch (const SolveFailure&)
        {
            return false;
        }
        std::swap(current, next);
        return true;
    }
};
} // namespace mars::fem::q21
#undef MARS_Q21_KERNEL
#undef MARS_Q21_DEV
#undef MARS_Q21_LOOP
#undef MARS_Q21_RUN
#undef MARS_Q21_LANE
#undef MARS_Q21_SYNC
#undef MARS_Q21_SCRATCH
