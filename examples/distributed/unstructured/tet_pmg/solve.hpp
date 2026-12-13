#pragma once
#include "cycle.hpp"
#include <cstring>
#include <cstdio>

namespace tet_solve
{
#ifdef __CUDACC__
void select_device()
{
    MPI_Comm node;
    MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, &node);
    int rank, ranks, count;
    MPI_Comm_rank(node, &rank);
    MPI_Comm_size(node, &ranks);
    MARS_CELLWISE_CK(cudaGetDeviceCount(&count));
    if (count < 1) throw std::runtime_error("no visible device");
    const int gpu = rank % count;
    MARS_CELLWISE_CK(cudaSetDevice(gpu));
    cudaDeviceProp prop;
    MARS_CELLWISE_CK(cudaGetDeviceProperties(&prop, gpu));
    std::vector<cudaUUID_t> uuids(ranks);
    MPI_Allgather(&prop.uuid, sizeof(prop.uuid), MPI_BYTE, uuids.data(), sizeof(prop.uuid), MPI_BYTE, node);
    for (int i = 0; i < rank; ++i)
        if (!std::memcmp(&uuids[i], &prop.uuid, sizeof(prop.uuid))) throw std::runtime_error("GPU assigned twice");
    MPI_Comm_free(&node);
}
#else
double dot(const Real& a, const Real& b)
{
    double l = std::inner_product(a.begin(), a.end(), b.begin(), 0.), g;
    MPI_Allreduce(&l, &g, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    return g;
}
int host_fcg(FineApply& op, Cycle& cycle, const Real& rhs, Real& x)
{
    Real r = rhs, z(r.size()), q(r.size());
    cycle.apply(r.data(), z.data());
    Real direction = z;
    double rho = dot(r, z), initial = rho;
    for (int it = 1; it <= 160; ++it)
    {
        op.apply(direction.data(), q.data());
        double den = dot(q, direction);
        if (!(den > 0 && rho > 0)) throw std::runtime_error("loss of positive curvature");
        for (size_t i = 0; i < r.size(); ++i)
        {
            x[i] += rho / den * direction[i];
            r[i] -= rho / den * q[i];
        }
        cycle.apply(r.data(), z.data());
        rho = dot(r, z);
        if (!std::isfinite(rho) || rho < 0) throw std::runtime_error("indefinite preconditioner");
        if (std::sqrt(rho / initial) <= 1e-12) return it;
        double beta = -dot(q, z) / den;
        for (size_t i = 0; i < r.size(); ++i)
            direction[i] = z[i] + beta * direction[i];
    }
    throw std::runtime_error("FCG did not converge");
}
#endif

void solve(int cells, const std::string& dir, int rank, int ranks, int repeats)
{
    Mesh m(cells, rank, ranks);
    Gather dss(m, 3, dir);
    FineApply op(m, dir);
    Cycle cycle(m, dir, op, dss);
    const int n = m.owned * 20;
    Array<double> rhs(m.rhs), x(n, 0.), raw(n), assembled(n), weights(n), summed_x(n);
    // Every local column participates, including boundary columns and both orientation signs.
    Real test(n);
    for (int k = 0; k < n; ++k)
        test[k] = std::sin(.13 * k + .17);
    x = test;
    op.apply(ptr(x), ptr(raw));
    auto actual = download(raw);
    for (int k = 0; k < n; ++k)
    {
        int e = k / 20, i = k % 20;
        double expected = 0.;
        for (int j = 0; j < 20; ++j)
            expected += m.stiffness[e % 6][20 * i + j] * test[20 * e + j];
        if (!std::isfinite(actual[k]) || std::abs(actual[k] - expected) > 2e-11 / cells)
            throw std::runtime_error("nodal element apply differs from independent MARS reference");
    }
#ifdef __CUDACC__
    Array<double> r(n), q(n), z(n), p(n);
    mars::cellwise::FcgReduction red(MPI_COMM_WORLD);
    auto apply  = [&](const double* u, double* v, cudaStream_t) { op.apply(u, v); };
    auto vcycle = [&](const double* r, double* z, cudaStream_t) { cycle.apply(r, z); };
    mars::cellwise::CyclePrecond<decltype(vcycle)> precond{vcycle, n};
#endif
    Real measured;
    int iterations = 0;
    for (int round = (repeats == 1 ? 1 : 0); round <= repeats; ++round)
    {
        ready();
        MPI_Barrier(MPI_COMM_WORLD);
        double start = MPI_Wtime();
#ifdef __CUDACC__
        auto result = mars::cellwise::fcg(apply, precond, ptr(rhs), ptr(x), n, ptr(r), ptr(q), ptr(z), ptr(p), red,
                                          1e-12, 160, 0);
        if (!std::isfinite(result.relative) || result.relative > 1e-12)
        {
            if (!rank)
                std::fprintf(stderr, "cells=%d ranks=%d round=%d FCG=%d relative=%.17g tolerance=1e-12\n",
                             cells, ranks, round, result.iterations, result.relative);
            throw std::runtime_error("FCG did not converge");
        }
        iterations = result.iterations;
#else
        std::fill(x.begin(), x.end(), 0.);
        iterations = host_fcg(op, cycle, rhs, x);
#endif
        ready();
        double local_time = MPI_Wtime() - start, max_time;
        MPI_Allreduce(&local_time, &max_time, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
        if (round) measured.push_back(max_time);
        if (!rank && repeats > 1)
            std::printf("round=%d iterations=%d max_rank_ms=%.6f\n", round, iterations, 1000 * max_time);
    }
    std::sort(measured.begin(), measured.end());
    const double max_time = measured[measured.size() / 2];
    op.apply(ptr(x), ptr(raw));
    auto v = ptr(raw);
    auto b = ptr(rhs);
    each(n, TET_FOR(int i) { v[i] = b[i] - v[i]; });
    dss.sum(v, ptr(assembled));
    each(n, TET_FOR(int i) { v[i] = 1.; });
    dss.sum(v, ptr(weights));
    dss.sum(ptr(x), ptr(summed_x));
    dss.sum(b, v);
    auto h = download(x), rr = download(assembled), mult = download(weights), sx = download(summed_x),
         load = download(raw);
    double local[4]{}, global[4]{};
    for (int i = 0; i < n; ++i)
    {
        if (!std::isfinite(h[i]) || !std::isfinite(rr[i]) || !std::isfinite(mult[i]) || mult[i] < 1 ||
            !std::isfinite(sx[i]) || !std::isfinite(load[i]))
            throw std::runtime_error("nonfinite or missing copy");
        local[0] = std::max(local[0], std::abs(h[i] - m.exact[i]));
        local[1] = std::max(local[1], std::abs(sx[i] / mult[i] - h[i]));
        if (m.diagonal[i])
        {
            local[2] = std::max(local[2], std::abs(rr[i]));
            local[3] = std::max(local[3], std::abs(load[i]));
        }
    }
    MPI_Allreduce(local, global, 4, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    double residual = global[2] / global[3];
    if (!rank)
        std::printf("p=3->1 cells=%d tets=%lld ranks=%d FCG=%d solution_max=%.3e copy_jump=%.3e true_residual_inf=%.3e "
                    "solve_ms=%.6f\n",
                    cells, 6LL * cells * cells * cells, ranks, iterations, global[0], global[1], residual,
                    1000 * max_time);
    if (!(global[0] < 1e-10 && global[1] < 1e-11 && residual < 1e-9))
        throw std::runtime_error("manufactured solution gate failed");
}

inline int run(int argc, char** argv)
{
    MPI_Init(&argc, &argv);
    int rank, ranks;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &ranks);
    try
    {
        if (argc < 2 || argc > 4)
            throw std::invalid_argument("usage: mars_marsir_tet_solve cells [kernel_directory [odd measured solves]]");
#ifdef MARS_MARSIR_KERNEL_DIR
        const std::string dir = argc >= 3 ? argv[2] : MARS_MARSIR_KERNEL_DIR;
#else
        const std::string dir = argc >= 3 ? argv[2] : ".";
#endif
        const int repeats = argc == 4 ? std::stoi(argv[3]) : 1;
        if (repeats < 1 || repeats % 2 == 0) throw std::invalid_argument("expected a positive odd number of solves");
#ifdef __CUDACC__
        tet_solve::select_device();
#endif
        tet_solve::hypre_ok(HYPRE_Init());
#ifdef __CUDACC__
        tet_solve::hypre_ok(HYPRE_SetMemoryLocation(HYPRE_MEMORY_DEVICE));
        tet_solve::hypre_ok(HYPRE_SetExecutionPolicy(HYPRE_EXEC_DEVICE));
        tet_solve::hypre_ok(HYPRE_SetSpMVUseVendor(0));
        tet_solve::hypre_ok(HYPRE_SetSpGemmUseVendor(0));
#endif
        tet_solve::solve(std::stoi(argv[1]), dir, rank, ranks, repeats);
        tet_solve::hypre_ok(HYPRE_Finalize());
        if (!rank) std::puts("TET PMG SOLVE: PASS");
    }
    catch (const std::exception& e)
    {
        std::fprintf(stderr, "rank %d: %s\n", rank, e.what());
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    MPI_Finalize();
    return 0;
}
} // namespace tet_solve
