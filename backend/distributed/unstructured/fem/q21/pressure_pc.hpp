#pragma once
#include "pressure_box.hpp"
#include <memory>

namespace mars::fem::q21
{
// Axis-aligned Dirichlet boundaries in reference space. The surrogate
// drops off-diagonal metric terms, never terms of the true pressure action.
struct HexFactors
{
    double scale[3];
    int blocked;
};
MARS_Q21_DEV double transverse(int blocked, int d, int row, int col)
{
    // On a half interval, integrating the three Q2 shapes gives
    // (5,8,-1)/24. The midpoint receives half of each Q1 endpoint.
    const bool wall = (blocked >> (2 * d + col)) & 1;
    return 4. + (wall ? 0. : (row == col ? 5. : -1.));
}
MARS_Q21_KERNEL void pc_factors(Mesh m, HexFactors* factors, const int* order, int* grouped)
{
    MARS_Q21_LOOP(i, m.ne)
    {
        const int e = order ? order[i] : i;
        if (order)
            for (int j = 0; j < 8; ++j)
                grouped[8 * i + j] = m.p[8 * e + j];
        const double center[3] = {.5, .5, .5};
        const Metric a         = metric(m, e, center);
        HexFactors f{};
        for (int d = 0; d < 3; d++)
        {
            f.scale[d] = dot(a.area[d], a.area[d]) / (576. * a.det);
            for (int s = 0; s < 2; s++)
            {
                const int face = m.v[e * 27 + index(3, d, 2 * s, 1, 1)];
                if (m.wall[face]) f.blocked |= 1 << (2 * d + s);
            }
        }
        factors[i] = f;
    }
}
// Each of the 12 internal pressure panels contributes opposite signs to
// its two rows. For the diagonal only the matching transverse column enters.
template<bool diagonal>
MARS_Q21_KERNEL void
surrogate(int count, const int* pressure_ids, const HexFactors* factors, const double* z, double* y)
{
    MARS_Q21_LOOP(k, 12 * count)
    {
        const int e = k / 12, d = k / 4 % 3, b = k / 2 % 2, c = k % 2;
        const int* ids     = pressure_ids + 8 * e;
        const HexFactors f = factors[e];
        const int t = (d + 1) % 3, r = (d + 2) % 3;
        const int lo = ids[index(2, d, 0, b, c)], hi = ids[index(2, d, 1, b, c)];
        double val = 0.;
        if constexpr (diagonal) { val = transverse(f.blocked, t, b, b) * transverse(f.blocked, r, c, c); }
        else
        {
            for (int j = 0; j < 4; ++j)
            {
                const int i0 = ids[index(2, d, 0, j / 2, j % 2)], i1 = ids[index(2, d, 1, j / 2, j % 2)];
                val += transverse(f.blocked, t, b, j / 2) * transverse(f.blocked, r, c, j % 2) * (z[i0] - z[i1]);
            }
        }
        val *= f.scale[d];
        add(y + lo, val);
        add(y + hi, diagonal ? val : -val);
    }
}
// Polynomial approximate inverse of the same wall-aware surrogate.
// Only the right preconditioner uses this trial interval. The surrogate
// is nonsymmetric and we make no spectral bound assumption in GMRES.
MARS_Q21_KERNEL void pressure_recurrence(int n,
                                         const double* diagonal,
                                         const double* r,
                                         double* z,
                                         double* work,
                                         double* change,
                                         double alpha,
                                         double beta,
                                         bool first)
{
    MARS_Q21_LOOP(i, n)
    {
        // Some corner slots belong only to halo elements on this rank.
        if (diagonal[i] == 0.)
        {
            z[i]      = 0.;
            change[i] = 0.;
            work[i]   = 0.;
            continue;
        }
        const double residual = -r[i] - (first ? 0. : work[i]);
        const double delta    = alpha * residual / diagonal[i] + (first ? 0. : beta * change[i]);
        z[i]                  = (first ? 0. : z[i]) + delta;
        change[i]             = delta;
        work[i]               = 0.;
    }
}
struct PressurePC
{
#ifdef __CUDACC__
    struct SmoothingStream
    {
        cudaStream_t stream{};
        cudaEvent_t ready{}, done{};
        SmoothingStream()
        {
            check(cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking));
            check(cudaEventCreateWithFlags(&ready, cudaEventDisableTiming));
            check(cudaEventCreateWithFlags(&done, cudaEventDisableTiming));
        }
        ~SmoothingStream()
        {
            cudaEventDestroy(done);
            cudaEventDestroy(ready);
            cudaStreamDestroy(stream);
        }
    };
    std::unique_ptr<SmoothingStream> side;
#endif
    bool overlap_grid=false;
    void grid_schedule(bool enabled)
    {
#ifdef __CUDACC__
        if (enabled && !side) side=std::make_unique<SmoothingStream>();
#endif
        overlap_grid=enabled;
    }
    double upper=1.9, lower=.17, coarse=1.;
    Mesh m;
    Buffer<HexFactors> factors;
    Buffer<> diagonal, work, directions, change;
    int sweeps = 8;
    const Exchange& exchange;
    int boundary_elements = 0;
    std::unique_ptr<Buffer<int>> grouped;
    std::unique_ptr<BoxCorrection> box;
    const int* pressure_ids() const { return grouped ? grouped->p : m.p; }
    PressurePC(Mesh mesh, int degree, const Exchange& ex)
        : m(mesh)
        , factors(m.ne)
        , diagonal(m.m)
        , work(m.m)
        , directions(m.m * degree)
        , change(m.m)
        , exchange(ex)
    {
    }
    void setup()
    {
        zero(diagonal.p, m.m);
        const auto nodes = exchange.pressure_boundary();
        if (nodes.count)
        {
            // Reorder only the preconditioner's connectivity and metric factors.
            // Every element touching a shared pressure point must finish before packing.
            Buffer<int> order(m.ne);
            boundary_elements = order_elements<8>(m.ne, m.m, m.p, nodes, order.p);
            grouped           = std::make_unique<Buffer<int>>(8 * m.ne);
            MARS_Q21_RUN(pc_factors, m.ne, m, factors.p, order.p, grouped->p);
        }
        else
            MARS_Q21_RUN(pc_factors, m.ne, m, factors.p, nullptr, nullptr);
        MARS_Q21_RUN(surrogate<true>, 12 * m.ne, m.ne, pressure_ids(), factors.p, nullptr, diagonal.p);
        exchange.assemble(diagonal.p, 1, true);
    }
    void set_box(PressureBox bounds)
    {
        box = std::make_unique<BoxCorrection>(bounds, m, diagonal.p);
        zero(box->local.p, m.m);
        MARS_Q21_RUN(surrogate<true>, 12 * m.ne, m.ne, pressure_ids(), factors.p, nullptr, box->local.p);
    }
    void local_action(int begin, int count, const double* z)
    {
        MARS_Q21_RUN(surrogate<false>, 12 * count, count, pressure_ids() + 8 * begin, factors.p + begin, z, work.p);
    }
    void action(const double* z)
    {
        if (!boundary_elements || boundary_elements == m.ne)
        {
            local_action(0, m.ne, z);
            exchange.assemble(work.p, 1, true);
            return;
        }
        local_action(0, boundary_elements, z);
        exchange.start_pressure(work.p);
        // The interior kernel writes no shared rows. Its default stream also
        // orders it before the scatter and the next polynomial update.
        local_action(boundary_elements, m.ne - boundary_elements, z);
        exchange.finish_pressure(work.p);
    }
    void apply(const double* r, double* z)
    {
        const double lo = lower, hi = upper, center = (hi + lo) / 2., half = (hi - lo) / 2.;
        const double* diag = diagonal.p;
        if (box)
        {
            zero(box->grid.p, box->grid.n);
            MARS_Q21_RUN(box_restrict, m.m, m.m, exchange.owned, box->n, box->points.p, diagonal.p, box->local.p, r,
                         box->rhs.p, box->grid.p, coarse);
            diag = box->local.p;
            r = box->rhs.p;
#ifdef __CUDACC__
            // Restriction produces both inputs. Only the local sweeps touch z and change.
            if (overlap_grid) {
                check(cudaEventRecord(side->ready, 0));
                check(cudaStreamWaitEvent(side->stream, side->ready, 0));
            }
#endif
        }
        double alpha = 1. / center;
        for (int j = 0; j < sweeps; ++j)
        {
            double beta = 0.;
            if (j)
            {
#ifdef __CUDACC__
                if (box && overlap_grid) {
                    surrogate<false><<<(12*m.ne+127)/128,128,0,side->stream>>>(m.ne,pressure_ids(),factors.p,z,work.p);
                    check(cudaGetLastError());
                } else
#endif
                if (box)
                    local_action(0, m.ne, z);
                else
                    action(z);
                const double gamma = half * half * alpha * (j == 1 ? .5 : .25);
                alpha              = 1. / (center - gamma);
                beta               = alpha * gamma;
            }
#ifdef __CUDACC__
            if (box && overlap_grid) {
                pressure_recurrence<<<(m.m+127)/128,128,0,side->stream>>>(m.m,diag,r,z,work.p,change.p,alpha,beta,j==0);
                check(cudaGetLastError());
            } else
#endif
            MARS_Q21_RUN(pressure_recurrence, m.m, m.m, diag, r, z, work.p, change.p, alpha, beta, j == 0);
        }
        if (box)
        {
#ifdef __CUDACC__
            if (overlap_grid) check(cudaEventRecord(side->done,side->stream));
#endif
            exchange.sum_grid(box->grid.p, box->tmp.p, box->grid.n);
            box->solve();
#ifdef __CUDACC__
            // Combine only when the independent pressure corrections are both complete.
            if (overlap_grid) check(cudaStreamWaitEvent(0,side->done,0));
#endif
            MARS_Q21_RUN(box_combine, m.m, m.m, box->n, box->points.p, diagonal.p, box->local.p, box->grid.p, z);
            exchange.assemble(z, 1, true);
        }
    }
};
} // namespace mars::fem::q21
