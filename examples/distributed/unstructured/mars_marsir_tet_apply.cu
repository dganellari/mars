// A MARSIR-generated collapsed-tet Laplacian (p = 3) against MARS's hand-written CUDA kernel
// (ho_laplacian_tet_apply_scalar) and the host reference (applyHoLaplacianTetElement) on E affine
// tets. Single GPU, no MPI.
//
//   mars_marsir_tet_apply [--ptx tet_laplacian_sm90.ptx | tet_cellwise_p3_sm90.ptx] [--elements E] [--reps r]
//
// Generated kernel contract (marsir-mlir/test/tet_gpu_pipeline.py): tet_laplacian(u, A, Ad, AT, AdT,
// B, Bd, C, Cd, g00 .. g22, y), every argument an MLIR memref descriptor; u, g.. and y have a
// leading element dimension. The scheduled kernel (--cellwise) publishes its launch shape as
// tet_laplacian__launch = {threads per block, elements per block}; the unscheduled one has none,
// does not use the thread index and runs one thread per block, one element each.

#include "backend/distributed/unstructured/fem/mars_ho_laplacian_tet.hpp"
#include "backend/distributed/unstructured/marsir/mars_marsir_ptx_operator.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <string>
#include <vector>

using namespace mars::fem;

#define TET_CK(x)                                                                             \
    do {                                                                                      \
        cudaError_t e_ = (x);                                                                 \
        if (e_ != cudaSuccess) {                                                              \
            std::printf("CUDA error %s at %s:%d\n", cudaGetErrorString(e_), __FILE__, __LINE__); \
            std::exit(1);                                                                     \
        }                                                                                     \
    } while (0)

namespace {

constexpr int P = 3, n = P + 1, W = P + 1, nq = n * n * n, W3 = W * W * W;

template <typename T>
T* upload(const std::vector<T>& h)
{
    T* d = nullptr;
    TET_CK(cudaMalloc(&d, h.size() * sizeof(T)));
    TET_CK(cudaMemcpy(d, h.data(), h.size() * sizeof(T), cudaMemcpyHostToDevice));
    return d;
}

// One memref descriptor as kernel parameters: allocated, aligned, offset, sizes, strides.
struct Memref {
    const double* ptr;
    long long offset = 0;
    std::vector<long long> sizes, strides;
    Memref(const double* p, std::vector<long long> s) : ptr(p), sizes(std::move(s)), strides(sizes.size(), 1)
    {
        for (int i = (int)sizes.size() - 2; i >= 0; --i) strides[i] = strides[i + 1] * sizes[i + 1];
    }
    void push(std::vector<void*>& args)
    {
        args.push_back(&ptr);
        args.push_back(&ptr);
        args.push_back(&offset);
        for (auto& v : sizes) args.push_back(&v);
        for (auto& v : strides) args.push_back(&v);
    }
};

float time_ms(int reps, const std::function<void()>& f)
{
    cudaEvent_t a, b;
    TET_CK(cudaEventCreate(&a));
    TET_CK(cudaEventCreate(&b));
    f();   // warm-up (JIT, caches)
    TET_CK(cudaEventRecord(a));
    for (int r = 0; r < reps; ++r) f();
    TET_CK(cudaEventRecord(b));
    TET_CK(cudaEventSynchronize(b));
    float ms = 0;
    TET_CK(cudaEventElapsedTime(&ms, a, b));
    TET_CK(cudaEventDestroy(a));
    TET_CK(cudaEventDestroy(b));
    return ms / reps;
}

}  // namespace

int main(int argc, char** argv)
{
    std::string ptx;
#ifdef MARS_MARSIR_KERNEL_DIR
    ptx = std::string(MARS_MARSIR_KERNEL_DIR) + "/tet_laplacian_sm90.ptx";
#endif
    long long E = 4096;
    int reps = 10;
    for (int i = 1; i + 1 < argc; i += 2) {
        if (!std::strcmp(argv[i], "--ptx")) ptx = argv[i + 1];
        else if (!std::strcmp(argv[i], "--elements")) E = std::atoll(argv[i + 1]);
        else if (!std::strcmp(argv[i], "--reps")) reps = std::atoi(argv[i + 1]);
        else { std::printf("unknown option %s\n", argv[i]); return 1; }
    }
    if (ptx.empty() || E <= 0 || reps <= 0) {
        std::printf("usage: %s [--ptx tet_laplacian_sm90.ptx] [--elements E] [--reps r]\n", argv[0]);
        return 1;
    }

    const HoTetOps<double> o = buildHoTetOps<double>(P);
    std::vector<double> AT(16), AdT(16);
    for (int p = 0; p < n; ++p)
        for (int i = 0; i < n; ++i) {
            AT[i * n + p] = o.A[p * n + i];
            AdT[i * n + p] = o.Ad[p * n + i];
        }

    // E affine tets: the reference corners of the tet test, perturbed per element.
    std::vector<double> u((size_t)E * W3, 0.0), yref((size_t)E * W3, 0.0), G6((size_t)E * nq * 6);
    std::vector<double> g9((size_t)9 * E * nq);   // g[c][e][point], c = 3 * row + column
    for (long long e = 0; e < E; ++e) {
        double V[4][3] = {{0.1, 0.2, 0.3}, {2.1, 0.3, 0.4}, {0.6, 1.7, 0.1}, {0.4, 0.5, 1.5}};
        for (int v = 0; v < 4; ++v)
            for (int d = 0; d < 3; ++d) V[v][d] += 0.2 * std::sin(0.37 * e + 1.3 * v + 0.7 * d);
        const std::vector<double> G = computeHoTetMetric<double>(V, o);
        std::copy(G.begin(), G.end(), G6.begin() + (size_t)e * nq * 6);
        static const int sym[9] = {0, 1, 2, 1, 3, 4, 2, 4, 5};
        for (int c = 0; c < 9; ++c)
            for (int x = 0; x < nq; ++x) g9[((size_t)c * E + e) * nq + x] = G[(size_t)x * 6 + sym[c]];
        for (int m = 0; m < o.nModes; ++m) {
            const auto& mm = o.modes[m];
            u[(size_t)e * W3 + ((size_t)mm[0] * W + mm[1]) * W + mm[2]] = std::sin(0.9 * m + 0.4 + 0.013 * e);
        }
        applyHoLaplacianTetElement<double>(o, G.data(), &u[(size_t)e * W3], &yref[(size_t)e * W3]);
    }

    double *d_u = upload(u), *d_A = upload(o.A), *d_Ad = upload(o.Ad), *d_AT = upload(AT), *d_AdT = upload(AdT);
    double *d_B = upload(o.B), *d_Bd = upload(o.Bd), *d_C = upload(o.C), *d_Cd = upload(o.Cd);
    double *d_G6 = upload(G6), *d_g9 = upload(g9), *d_yh = nullptr, *d_yg = nullptr;
    TET_CK(cudaMalloc(&d_yh, u.size() * sizeof(double)));
    TET_CK(cudaMalloc(&d_yg, u.size() * sizeof(double)));
    // NaN everywhere, so a copy the generated kernel fails to write shows up in the comparison.
    TET_CK(cudaMemset(d_yg, 0xff, u.size() * sizeof(double)));

    CUmodule module = mars::marsir::load_ptx(ptx);
    CUfunction fn = nullptr;
    MARS_MARSIR_CU(cuModuleGetFunction(&fn, module, "tet_laplacian"));
    unsigned threads = 1;
    long long per_block = 1;
    CUdeviceptr shape = 0;
    size_t shape_bytes = 0;
    if (cuModuleGetGlobal(&shape, &shape_bytes, module, "tet_laplacian__launch") == CUDA_SUCCESS &&
        shape_bytes == sizeof(long long[2])) {
        long long v[2];
        MARS_MARSIR_CU(cuMemcpyDtoH(v, shape, sizeof(v)));
        threads = (unsigned)v[0];
        per_block = v[1];
    }
    std::vector<Memref> refs;
    refs.emplace_back(d_u, std::vector<long long>{E, n, n, n});
    refs.emplace_back(d_A, std::vector<long long>{n, n});
    refs.emplace_back(d_Ad, std::vector<long long>{n, n});
    refs.emplace_back(d_AT, std::vector<long long>{n, n});
    refs.emplace_back(d_AdT, std::vector<long long>{n, n});
    refs.emplace_back(d_B, std::vector<long long>{W, W, n});
    refs.emplace_back(d_Bd, std::vector<long long>{W, W, n});
    refs.emplace_back(d_C, std::vector<long long>{W, W, W, n});
    refs.emplace_back(d_Cd, std::vector<long long>{W, W, W, n});
    for (int c = 0; c < 9; ++c) refs.emplace_back(d_g9 + (size_t)c * E * nq, std::vector<long long>{E, n, n, n});
    refs.emplace_back(d_yg, std::vector<long long>{E, n, n, n});
    std::vector<void*> args;
    for (auto& r : refs) r.push(args);

    auto generated = [&] {
        MARS_MARSIR_CU(cuLaunchKernel(fn, (unsigned)((E + per_block - 1) / per_block), 1, 1, threads, 1, 1, 0, nullptr,
                                      args.data(), nullptr));
    };
    auto hand = [&] {
        ho_laplacian_tet_apply_scalar<double, P><<<(unsigned)((E + 127) / 128), 128>>>(d_u, d_yh, d_A, d_Ad, d_B, d_Bd,
                                                                                      d_C, d_Cd, d_G6, (size_t)E);
    };
    generated();
    hand();
    TET_CK(cudaGetLastError());
    TET_CK(cudaDeviceSynchronize());

    std::vector<double> yg(u.size()), yh(u.size());
    TET_CK(cudaMemcpy(yg.data(), d_yg, yg.size() * sizeof(double), cudaMemcpyDeviceToHost));
    TET_CK(cudaMemcpy(yh.data(), d_yh, yh.size() * sizeof(double), cudaMemcpyDeviceToHost));
    double scale = 0, err_gen = 0, err_hand = 0, gen_hand = 0;
    for (long long e = 0; e < E; ++e)
        for (int m = 0; m < o.nModes; ++m) {
            const auto& mm = o.modes[m];
            const size_t x = (size_t)e * W3 + ((size_t)mm[0] * W + mm[1]) * W + mm[2];
            if (!std::isfinite(yg[x]) || !std::isfinite(yh[x]) || !std::isfinite(yref[x])) {
                std::fprintf(stderr, "Nonfinite tet output at element %lld, mode %d: generated %g, hand %g, host %g\n",
                             e, m, yg[x], yh[x], yref[x]);
                return 1;
            }
            scale = std::max(scale, std::fabs(yref[x]));
            err_gen = std::max(err_gen, std::fabs(yg[x] - yref[x]));
            err_hand = std::max(err_hand, std::fabs(yh[x] - yref[x]));
            gen_hand = std::max(gen_hand, std::fabs(yg[x] - yh[x]));
        }
    const double tol = 1e-12 * scale;
    std::printf("tet p=%d, %lld affine elements, %d modes each; generated kernel %s: %u threads, %lld elements per block\n",
                P, E, o.nModes, ptx.c_str(), threads, per_block);
    std::printf("  max |generated - host| = %.3e, max |hand - host| = %.3e, max |generated - hand| = %.3e (scale %.3e)\n",
                err_gen, err_hand, gen_hand, scale);

    const float ms_gen = time_ms(reps, generated), ms_hand = time_ms(reps, hand);
    std::printf("  time per apply: generated %.3f ms, hand %.3f ms (the hand kernel is a one-thread-per-element prototype)\n",
                ms_gen, ms_hand);
    const bool pass = err_gen <= tol && err_hand <= tol;
    std::printf("TET APPLY: %s\n", pass ? "PASS" : "FAIL");

    cuModuleUnload(module);
    for (double* d : {d_u, d_A, d_Ad, d_AT, d_AdT, d_B, d_Bd, d_C, d_Cd, d_G6, d_g9, d_yh, d_yg}) cudaFree(d);
    return pass ? 0 : 1;
}
