#pragma once
#include "mars_projection_flow.hpp"
#include "q21/halo.hpp"
#include "q21/gmres.hpp"
#include "q21/momentum_pc.hpp"
#include "q21/convection.hpp"
#include "q21/pressure_geometry.hpp"
#include "q21/momentum_grid.hpp"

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

MARS_Q21_KERNEL void setup_lift(
    Mesh m, const double* local_mass, const double* diag, const double* den, int rank, double* scale, int* copies)
{
    MARS_Q21_LOOP(i, m.n)
    {
        const double d = local_mass[i] + diag[i];
        scale[i]       = d > 0. ? sqrt(d / den[i]) : 0.;
        copies[i]      = rank;
    }
}
MARS_Q21_KERNEL void scale_rhs(Mesh m, const double* scale, const double* r, double* out)
{
    MARS_Q21_LOOP(k, 3 * m.n)
    {
        double f = scale[k % m.n];
        out[k]   = f > 0. ? r[k] / f : 0.;
    }
}
MARS_Q21_KERNEL void local_action(Mesh m,
                                  const double* scale,
                                  const double* mass,
                                  const double* den,
                                  const double* w,
                                  const double* z,
                                  double* y,
                                  double dt,
                                  double a)
{
    MARS_Q21_LOOP(k, 3 * m.n)
    {
        int i    = k % m.n;
        double f = scale[i];
        // The jump disappears when summed with weights f over all copies.
        y[k] =
            m.wall[i] || !f ? 0. : (mass[i] * z[k] + dt * y[k] + a * den[i] * (w[k] - f * f * z[k])) / (m.mass[i] * f);
    }
}
enum class MomentumSchedule
{
    direct,
    split,
    overlap_input,
    overlap_both
};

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
    std::unique_ptr<Buffer<int>> velocity_order;
    int boundary_elements     = 0;
    MomentumSchedule schedule = MomentumSchedule::direct;

    std::unique_ptr<RootGrid> root;
    std::unique_ptr<Buffer<>> coarse_u;
    int use_root    = 0;
    bool concurrent = false;
    double penalty  = 0.;
    Buffer<> scale{m.n};
    Buffer<int> copies{m.n};
    void jump_action(const double* r, double* z, double* y)
    {
        // Save the unassembled direction before the shared sum overwrites it.
        MARS_Q21_RUN(scale_rhs, 3 * m.n, m, scale.p, r, y);
        if (use_root)
        {
            auto& v = velocity_pc;
            require(v.local_sweeps >= 2 && v.interval > 0., "invalid local smoother");
#ifdef __CUDACC__
            require(!concurrent || pc.side != nullptr, "no smoothing stream");
#endif
            // Additive smoothing uses the original RHS. The two streams
            // meet before the coarse update is added to the local result.
            const int n         = 3 * m.n;
            const double center = 1. + v.interval * .5, half = 1. - v.interval * .5;
            double alpha    = 1. / center;
            double* current = v.local_sweeps % 2 ? z : v.work.p;
            double* next    = v.local_sweeps % 2 ? v.work.p : z;
            auto run        = [&](int first, int end, bool async)
            {
                for (int j = first; j < end; ++j)
                {
                    if (!j)
                    {
#ifdef __CUDACC__
                        if (async)
                        {
                            interface_first<<<(n + 127) / 128, 128, 0, pc.side->stream>>>(
                                m, v.denominator.p, y, current, alpha, v.local_mass.p, v.diagonal.p, v.impedance);
                            check(cudaGetLastError());
                            continue;
                        }
#endif
                        MARS_Q21_RUN(interface_first, n, m, v.denominator.p, y, current, alpha, v.local_mass.p,
                                     v.diagonal.p, v.impedance);
                        continue;
                    }
                    const double gamma = half * half * alpha * (j == 1 ? .5 : .25);
                    alpha              = 1. / (center - gamma);
#ifdef __CUDACC__
                    if (async)
                    {
                        interface_sweep<<<(n + 127) / 128, 128, 0, pc.side->stream>>>(
                            m, v.graph.rows, v.local_mass.p, v.diagonal.p, v.denominator.p, y, current, next, alpha,
                            alpha * gamma, j == 1, j + 1 == v.local_sweeps, v.impedance, v.boost, g.p);
                        check(cudaGetLastError());
                    }
                    else
#endif
                    {
                        MARS_Q21_RUN(interface_sweep, n, m, v.graph.rows, v.local_mass.p, v.diagonal.p, v.denominator.p,
                                     y, current, next, alpha, alpha * gamma, j == 1, j + 1 == v.local_sweeps,
                                     v.impedance, v.boost, g.p);
                    }
                    std::swap(current, next);
                }
            };
#ifdef __CUDACC__
            if (concurrent)
            {
                check(cudaEventRecord(pc.side->ready, 0));
                check(cudaStreamWaitEvent(pc.side->stream, pc.side->ready, 0));
            }
#endif
            if (concurrent) run(0, v.local_sweeps, true);
#ifdef __CUDACC__
            if (concurrent) check(cudaEventRecord(pc.side->done, pc.side->stream));
#endif
            root->correct(v, scale.p, r, coarse_u->p, use_root);
#ifdef __CUDACC__
            if (concurrent) check(cudaStreamWaitEvent(0, pc.side->done, 0));
#endif
            if (!concurrent)
            {
                MARS_Q21_RUN(subtract_grid, n, m, v.graph.rows, v.local_mass.p, scale.p, coarse_u->p, y);
                run(0, v.local_sweeps, false);
            }
            MARS_Q21_RUN(restore_grid, n, m, scale.p, coarse_u->p, z, g.p);
        }
        else
            velocity_pc.apply_local(y, z, g.p);
        if (schedule != MomentumSchedule::direct && boundary_elements && boundary_elements < m.ne)
        {
            zero(y, 3 * m.n);
            exchange.start_velocity(z);
            transport.accumulate(m, z, y, fixed, nu, velocity_order->p + boundary_elements, m.ne - boundary_elements);
            exchange.finish_velocity(z);
            transport.accumulate(m, z, y, fixed, nu, velocity_order->p, boundary_elements);
        }
        else
        {
            exchange.assemble(z, 3, false);
            transport.apply(m, z, y, fixed, nu);
        }
        MARS_Q21_RUN(local_action, 3 * m.n, m, scale.p, velocity_pc.local_mass.p, velocity_pc.denominator.p, g.p, z, y,
                     dt, penalty);
    }
    void split_action(const double* r, double* z, double* y)
    {
        const int interior = m.ne - boundary_elements;
        const int first    = schedule == MomentumSchedule::overlap_both ? (interior + 1) / 2 : interior;
        auto accumulate    = [&](int start, int count)
        { transport.accumulate(m, z, y, fixed, nu, velocity_order->p + start, count); };
        velocity_pc.apply_local(r, z);
        zero(y, 3 * m.n);
        // Only private elements can read the direction before its shared sum arrives.
        exchange.start_velocity(z);
        if (schedule == MomentumSchedule::split) exchange.finish_velocity(z);
        accumulate(boundary_elements, first);
        if (schedule != MomentumSchedule::split) exchange.finish_velocity(z);

        // All local contributions to shared rows are ready. The remaining
        // elements add only to private rows, in the same stream as the first two groups.
        accumulate(0, boundary_elements);
        exchange.start_velocity(y);
        accumulate(boundary_elements + first, interior - first);
        exchange.finish_velocity(y);
        MARS_Q21_RUN(momentum, 3 * m.n, m, z, y, dt);
    }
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
    void prepare_grid(int N, const int* gid)
    {
        require(N >= 4 && N <= 64 && N % 4 == 0 && gid, "expected logical cube indices");
        coarse_u = std::make_unique<Buffer<>>(3 * m.n);
        root     = std::make_unique<RootGrid>(velocity_pc, N, gid, 8);
    }
    void configure_ring(bool enabled, bool tensor, bool additive, bool profile)
    {
        require(!enabled || root != nullptr, "prepare the coarse grid first");
        use_root   = enabled ? 2 : 0;
        concurrent = enabled && additive;
        if (root)
        {
            root->tensor  = tensor;
            root->measure = profile;
        }
    }
    void ring_data(double* out) const
    {
        if (!root) return;
        std::copy_n(root->phase, 5, out);
        out[5] = root->ring.sent;
        out[6] = root->ring.received;
        out[7] = root->ring.messages->peer.size();
    }
    void set_schedule(double lo, bool overlap)
    {
        velocity_pc.interval = lo;
        pc.grid_schedule(overlap);
    }
    void report_pairs() const
    {
        std::printf("PAIRS %d %d %d\n", solver.pairs, solver.failed, solver.extra);
        std::printf("PRESS_PAIRS %d %d %d\n", solver.ppairs, solver.pfailed, solver.pextra);
    }
    void tune(double a, double b, double c)
    {
        pc.upper  = a;
        pc.lower  = b;
        pc.coarse = c;
    }
    void set_jump(double a, double b, double c)
    {
        penalty               = a;
        velocity_pc.boost     = c;
        velocity_pc.impedance = b;
        if (a)
            MARS_Q21_RUN(setup_lift, m.n, m, velocity_pc.local_mass.p, velocity_pc.diagonal.p,
                         velocity_pc.denominator.p, exchange.owned.rank, scale.p, copies.p);
        solver.lift       = a ? scale.p : nullptr;
        solver.all_copies = copies.p;
    }
    void shift(double s)
    {
        solver.pressure_shift = s == 0 ? -1. : s;
        solver.ppairs = solver.pfailed = solver.pextra = 0;
        solver.shift                                   = s < 0 ? -1. : 1.;
        solver.pairs = solver.failed = solver.extra = 0;
    }
    void set_local_momentum_sweeps(int count)
    {
        require(count >= 2, "local momentum preconditioning needs at least two sweeps");
        velocity_pc.local_sweeps = count;
    }
    void set_momentum_schedule(MomentumSchedule choice)
    {
        if (choice != MomentumSchedule::direct && !velocity_order)
        {
            require(velocity_pc.local_sweeps > 0, "enable local momentum sweeps before splitting transport");
            const auto shared = exchange.velocity_boundary();
            if (shared.count)
            {
                velocity_order    = std::make_unique<Buffer<int>>(m.ne);
                boundary_elements = order_elements<27>(m.ne, m.n, m.v, shared, velocity_order->p);
            }
        }
        schedule = choice;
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
        if (penalty)
            solver.solve(3 * m.n, rhs.p, next, apply, nullptr, velocity_pc,
                         [&](const double* r, double* z, double* y) { jump_action(r, z, y); });
        else if (schedule == MomentumSchedule::direct || !boundary_elements || boundary_elements == m.ne)
            solver.solve(3 * m.n, rhs.p, next, apply, nullptr, velocity_pc);
        else
            solver.solve(3 * m.n, rhs.p, next, apply, nullptr, velocity_pc,
                         [&](const double* r, double* z, double* y) { split_action(r, z, y); });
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
