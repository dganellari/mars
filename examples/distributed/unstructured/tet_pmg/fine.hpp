#pragma once
#include "device.hpp"

namespace tet_solve
{
#ifndef __CUDACC__
// Bare-pointer ABI for the fixed-size buffers emitted from tet_laplacian.op.
extern "C" void tet_laplacian(const double*,
                              const double*,
                              const double*,
                              const double*,
                              const double*,
                              const double*,
                              const double*,
                              const double*,
                              const double*,
                              const double*,
                              const double*,
                              const double*,
                              const double*,
                              const double*,
                              const double*,
                              const double*,
                              const double*,
                              const double*,
                              double*);
#endif
class FineApply
{
    const Mesh& mesh;
    Array<double> vi, u, y, geometry;
    Array<int> slots;
    std::vector<Array<double>> tables;
#ifdef __CUDACC__
    CUmodule ptx_module;
    CUfunction function;
    int block, per_block;
    struct Descriptor
    {
        const double* data;
        long long offset = 0;
        std::vector<long long> shape, stride;
        Descriptor(const double* p, std::vector<long long> dims)
            : data(p)
            , shape(dims)
            , stride(dims.size(), 1)
        {
            for (int i = int(dims.size()) - 2; i >= 0; --i)
                stride[i] = stride[i + 1] * dims[i + 1];
        }
        void append(std::vector<void*>& args)
        {
            args.insert(args.end(), {&data, &data, &offset});
            for (auto& x : shape)
                args.push_back(&x);
            for (auto& x : stride)
                args.push_back(&x);
        }
    };
    std::vector<Descriptor> refs;
    std::vector<void*> args;
#endif
public:
    FineApply(const Mesh& m, const std::string& dir)
        : mesh(m)
        , vi(m.nodes.Vinv)
        , u(m.owned * 64, 0.)
        , y(u.size())
    {
        const auto& o = m.op;
        Indices index;
        for (auto a : o.modes)
            index.push_back((a[0] * 4 + a[1]) * 4 + a[2]);
        slots = index;
        Real at(16), adt(16);
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j)
            {
                at[4 * i + j]  = o.A[4 * j + i];
                adt[4 * i + j] = o.Ad[4 * j + i];
            }
        for (const auto* v : std::array<const Real*, 8>{&o.A, &o.Ad, &at, &adt, &o.B, &o.Bd, &o.C, &o.Cd})
            tables.emplace_back(*v);
        const int sym[9] = {0, 1, 2, 1, 3, 4, 2, 4, 5};
        Real g(size_t(m.owned) * 64 * 9);
        for (int c = 0; c < 9; ++c)
            for (int e = 0; e < m.owned; ++e)
                for (int q = 0; q < 64; ++q)
                    g[(size_t(c) * m.owned + e) * 64 + q] = m.metric[e % 6][6 * q + sym[c]];
        geometry = g;
#ifdef __CUDACC__
        ptx_module = mars::marsir::load_ptx(dir + "/tet_cellwise_p3_sm90.ptx");
        MARS_MARSIR_CU(cuModuleGetFunction(&function, ptx_module, "tet_laplacian"));
        CUdeviceptr addr;
        size_t bytes;
        MARS_MARSIR_CU(cuModuleGetGlobal(&addr, &bytes, ptx_module, "tet_laplacian__launch"));
        long long shape[2];
        if (bytes != sizeof(shape)) throw std::runtime_error("invalid tetrahedral kernel launch metadata");
        MARS_MARSIR_CU(cuMemcpyDtoH(shape, addr, bytes));
        block     = shape[0];
        per_block = shape[1];
        if (block <= 0 || block > 1024 || per_block <= 0) throw std::runtime_error("invalid tetrahedral launch shape");
        std::vector<long long> field{m.owned, 4, 4, 4};
        refs.emplace_back(ptr(u), field);
        for (int i = 0; i < 8; ++i)
            refs.emplace_back(ptr(tables[i]), std::vector<long long>(i < 4 ? 2 : i < 6 ? 3 : 4, 4));
        for (int c = 0; c < 9; ++c)
            refs.emplace_back(ptr(geometry) + size_t(c) * 64 * m.owned, field);
        refs.emplace_back(ptr(y), field);
        for (auto& r : refs)
            r.append(args);
#endif
    }
    FineApply(const FineApply&) = delete;
    ~FineApply()
    {
#ifdef __CUDACC__
        cuModuleUnload(ptx_module);
#endif
    }
    void apply(const double* in, double* out)
    {
        const int n = 20 * mesh.owned;
        auto V      = ptr(vi);
        auto idx    = ptr(slots);
        auto a      = ptr(u);
        auto b      = ptr(y);
        // The generated operator expects modes. Residuals are dual, so the return map is V^{-T}.
        each(
            n, TET_FOR(int i) {
                int e = i / 20, m = i % 20;
                double v = 0.;
                for (int j = 0; j < 20; ++j)
                    v += V[20 * m + j] * in[20 * e + j];
                a[64 * e + idx[m]] = v;
            });
#ifdef __CUDACC__
        MARS_MARSIR_CU(cuLaunchKernel(function, (mesh.owned + per_block - 1) / per_block, 1, 1, block, 1, 1, 0, nullptr,
                                      args.data(), nullptr));
#else
        for (int e = 0; e < mesh.owned; ++e)
        {
            const double* g[9];
            for (int c = 0; c < 9; ++c)
                g[c] = geometry.data() + (size_t(c) * mesh.owned + e) * 64;
            tet_laplacian(a + 64 * e, tables[0].data(), tables[1].data(), tables[2].data(), tables[3].data(),
                          tables[4].data(), tables[5].data(), tables[6].data(), tables[7].data(), g[0], g[1], g[2],
                          g[3], g[4], g[5], g[6], g[7], g[8], b + 64 * e);
        }
#endif
        each(
            n, TET_FOR(int i) {
                int e = i / 20, j = i % 20;
                double v = 0.;
                for (int m = 0; m < 20; ++m)
                    v += V[20 * m + j] * b[64 * e + idx[m]];
                out[i] = v;
            });
    }
};
} // namespace tet_solve
