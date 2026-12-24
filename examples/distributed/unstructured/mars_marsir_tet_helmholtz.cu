// The MARSIR-generated collapsed-tet Helmholtz operator y = K u + M u (p = 3,
// marsir-mlir/generated/tet_helmholtz_p3_sm90.ptx) on E affine tets, on Nektar++'s collapsed
// quadrature (5 Gauss-Lobatto-Legendre x 4 Gauss-Radau-Jacobi (1,0) x 4 Gauss-Radau-Jacobi (2,0)
// points), checked on every element against MARS's host apply applyHoHelmholtzTetElement (lambda = 1).
// The operator, basis (orthogonal, 20 modal coefficients) and quadrature are those of NektarIR's tet
// Helmholtz, for a paired comparison. Single GPU, no MPI.
//
//   mars_marsir_tet_helmholtz [--ptx tet_helmholtz_p3_sm90.ptx] [--elements E] [--reps r]
//
// Kernel contract (marsir-mlir/test/tet_gpu_pipeline.py --helmholtz): tet_helmholtz(u, A, Ad, AT, AdT, B,
// Bd, C, Cd, g00, g01, g02, g11, g12, g22, wm, y), every argument an MLIR memref descriptor; u and y are
// E x 4 x 4 x 4 (modal, p + q + r <= 3 used), the seven point fields E x 5 x 4 x 4; launch shape
// tet_helmholtz__launch = {threads per block, elements per block}.

#include "backend/distributed/unstructured/fem/mars_ho_laplacian_tet.hpp"
#include "backend/distributed/unstructured/marsir/mars_marsir_ptx_operator.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

using namespace mars::fem;

#define TH_CK(x)                                                                              \
    do {                                                                                      \
        cudaError_t e_ = (x);                                                                 \
        if (e_ != cudaSuccess) {                                                              \
            std::printf("CUDA error %s at %s:%d\n", cudaGetErrorString(e_), __FILE__, __LINE__); \
            std::exit(1);                                                                     \
        }                                                                                     \
    } while (0)

namespace {

constexpr int P = 3, W = P + 1, W3 = W * W * W;

template <typename T>
T* upload(const std::vector<T>& h)
{
    T* d = nullptr;
    TH_CK(cudaMalloc(&d, h.size() * sizeof(T)));
    TH_CK(cudaMemcpy(d, h.data(), h.size() * sizeof(T), cudaMemcpyHostToDevice));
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

}  // namespace

int main(int argc, char** argv)
{
    std::string ptx;
#ifdef MARS_MARSIR_KERNEL_DIR
    ptx = std::string(MARS_MARSIR_KERNEL_DIR) + "/tet_helmholtz_p3_sm90.ptx";
#endif
    long long E = 32768;
    int reps = 50;
    for (int i = 1; i + 1 < argc; i += 2) {
        if (!std::strcmp(argv[i], "--ptx")) ptx = argv[i + 1];
        else if (!std::strcmp(argv[i], "--elements")) E = std::atoll(argv[i + 1]);
        else if (!std::strcmp(argv[i], "--reps")) reps = std::atoi(argv[i + 1]);
        else { std::printf("unknown option %s\n", argv[i]); return 1; }
    }
    if (ptx.empty() || E <= 0 || reps <= 0) {
        std::printf("usage: %s [--ptx tet_helmholtz_p3_sm90.ptx] [--elements E] [--reps r]\n", argv[0]);
        return 1;
    }

    const HoTetOps<double> o = buildHoTetOpsNektar<double>(P);
    const long long na = o.na, nb = o.nb, nc = o.nc, nq = o.nq;
    std::vector<double> AT((size_t)na * W), AdT((size_t)na * W);
    for (int p = 0; p < W; ++p)
        for (int i = 0; i < na; ++i) {
            AT[(size_t)i * W + p] = o.A[(size_t)p * na + i];
            AdT[(size_t)i * W + p] = o.Ad[(size_t)p * na + i];
        }

    // E affine tets: the reference corners of the tet tests, perturbed per element.
    std::vector<double> u((size_t)E * W3, 0.0), yref((size_t)E * W3, 0.0), fields((size_t)7 * E * nq);
    for (long long e = 0; e < E; ++e) {
        double V[4][3] = {{0.1, 0.2, 0.3}, {2.1, 0.3, 0.4}, {0.6, 1.7, 0.1}, {0.4, 0.5, 1.5}};
        for (int v = 0; v < 4; ++v)
            for (int d = 0; d < 3; ++d) V[v][d] += 0.2 * std::sin(0.37 * e + 1.3 * v + 0.7 * d);
        const std::vector<double> G = computeHoTetMetric<double>(V, o), Wm = computeHoTetMassWeights<double>(V, o);
        for (int c = 0; c < 6; ++c)
            for (int x = 0; x < nq; ++x) fields[((size_t)c * E + e) * nq + x] = G[(size_t)x * 6 + c];
        for (int x = 0; x < nq; ++x) fields[((size_t)6 * E + e) * nq + x] = Wm[x];
        for (int m = 0; m < o.nModes; ++m) {
            const auto& mm = o.modes[m];
            u[(size_t)e * W3 + ((size_t)mm[0] * W + mm[1]) * W + mm[2]] = std::sin(0.9 * m + 0.4 + 0.013 * e);
        }
        applyHoHelmholtzTetElement<double>(o, G.data(), Wm.data(), 1.0, &u[(size_t)e * W3], &yref[(size_t)e * W3]);
    }

    double *d_u = upload(u), *d_A = upload(o.A), *d_Ad = upload(o.Ad), *d_AT = upload(AT), *d_AdT = upload(AdT);
    double *d_B = upload(o.B), *d_Bd = upload(o.Bd), *d_C = upload(o.C), *d_Cd = upload(o.Cd);
    double *d_f = upload(fields), *d_y = nullptr;
    TH_CK(cudaMalloc(&d_y, u.size() * sizeof(double)));
    // NaN everywhere, so a mode the kernel fails to write shows up in the comparison.
    TH_CK(cudaMemset(d_y, 0xff, u.size() * sizeof(double)));

    CUmodule module = mars::marsir::load_ptx(ptx);
    CUfunction fn = nullptr;
    MARS_MARSIR_CU(cuModuleGetFunction(&fn, module, "tet_helmholtz"));
    CUdeviceptr shape = 0;
    size_t shape_bytes = 0;
    MARS_MARSIR_CU(cuModuleGetGlobal(&shape, &shape_bytes, module, "tet_helmholtz__launch"));
    if (shape_bytes != sizeof(long long[2])) { std::printf("unexpected launch shape\n"); return 1; }
    long long launch[2];
    MARS_MARSIR_CU(cuMemcpyDtoH(launch, shape, sizeof(launch)));
    std::vector<Memref> refs;
    refs.emplace_back(d_u, std::vector<long long>{E, W, W, W});
    refs.emplace_back(d_A, std::vector<long long>{W, na});
    refs.emplace_back(d_Ad, std::vector<long long>{W, na});
    refs.emplace_back(d_AT, std::vector<long long>{na, W});
    refs.emplace_back(d_AdT, std::vector<long long>{na, W});
    refs.emplace_back(d_B, std::vector<long long>{W, W, nb});
    refs.emplace_back(d_Bd, std::vector<long long>{W, W, nb});
    refs.emplace_back(d_C, std::vector<long long>{W, W, W, nc});
    refs.emplace_back(d_Cd, std::vector<long long>{W, W, W, nc});
    for (int c = 0; c < 7; ++c) refs.emplace_back(d_f + (size_t)c * E * nq, std::vector<long long>{E, na, nb, nc});
    refs.emplace_back(d_y, std::vector<long long>{E, W, W, W});
    std::vector<void*> args;
    for (auto& r : refs) r.push(args);
    auto apply = [&] {
        MARS_MARSIR_CU(cuLaunchKernel(fn, (unsigned)((E + launch[1] - 1) / launch[1]), 1, 1, (unsigned)launch[0], 1, 1,
                                      0, nullptr, args.data(), nullptr));
    };
    apply();
    TH_CK(cudaGetLastError());
    TH_CK(cudaDeviceSynchronize());

    std::vector<double> y(u.size());
    TH_CK(cudaMemcpy(y.data(), d_y, y.size() * sizeof(double), cudaMemcpyDeviceToHost));
    double scale = 0, err = 0;
    for (long long e = 0; e < E; ++e)
        for (const auto& mm : o.modes) {
            const size_t x = (size_t)e * W3 + ((size_t)mm[0] * W + mm[1]) * W + mm[2];
            if (!std::isfinite(y[x]) || !std::isfinite(yref[x])) {
                std::printf("Nonfinite output at element %lld: generated %g, host %g\n", e, y[x], yref[x]);
                return 1;
            }
            scale = std::max(scale, std::fabs(yref[x]));
            err = std::max(err, std::fabs(y[x] - yref[x]));
        }

    cudaEvent_t a, b;
    TH_CK(cudaEventCreate(&a));
    TH_CK(cudaEventCreate(&b));
    TH_CK(cudaEventRecord(a));
    for (int r = 0; r < reps; ++r) apply();
    TH_CK(cudaEventRecord(b));
    TH_CK(cudaEventSynchronize(b));
    float total = 0;
    TH_CK(cudaEventElapsedTime(&total, a, b));
    const double ms = total / reps;
    std::printf("tet Helmholtz p=%d, points %lldx%lldx%lld, %lld affine elements, %d modes each; %lld threads, %lld "
                "elements per block\n", P, na, nb, nc, E, o.nModes, launch[0], launch[1]);
    std::printf("  max |generated - host| = %.3e (scale %.3e)\n", err, scale);
    std::printf("  time per apply %.4f ms over %d applies, %.2f element-local GDoF/s\n", ms, reps,
                (double)E * o.nModes / (ms * 1e6));
    const bool pass = err <= 1e-12 * scale;
    std::printf("TET HELMHOLTZ: %s\n", pass ? "PASS" : "FAIL");

    cuModuleUnload(module);
    for (double* d : {d_u, d_A, d_Ad, d_AT, d_AdT, d_B, d_Bd, d_C, d_Cd, d_f, d_y}) cudaFree(d);
    return pass ? 0 : 1;
}
