// CPU gate of the scheduled collapsed-tet operators (test/tet_gpu_pipeline.py --cellwise | --helmholtz
// --emulate): the emulated kernel on E perturbed affine tets against MARS's hand-written host apply
// (backend/distributed/unstructured/fem/mars_ho_laplacian_tet.hpp, itself checked against a dense
// oracle by marsir-compiler/tests/validate_tet.py):
//   default         tet_laplacian, P+1 Gauss-Jacobi points per direction, against
//                   applyHoLaplacianTetElement; the metric as its nine components g00..g22
//   TET_HELMHOLTZ   tet_helmholtz (K + M), Nektar++'s collapsed rule (P+2 Gauss-Lobatto-Legendre,
//                   P+1 Gauss-Radau-Jacobi), against applyHoHelmholtzTetElement with lambda = 1; the
//                   metric as its six symmetric components and the mass weight
//
// The unused slots of u (p + q + r > 3) hold NaN and y starts as NaN: the result is finite and
// matches only if the masked simplex sweeps ignore the unused slots and every mode is written.
// The kernel contracts its multiply-adds into fma and the host apply does not, so the check is
// relative (1e-13 of the largest output), not bitwise.
//
// Usage: emu_tet [E] (default 9: a partial last block at 8 elements per block)
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <thread>
#include <vector>

#include "emu_warp_runtime.h"
#include "../../backend/distributed/unstructured/fem/mars_ho_laplacian_tet.hpp"

using D2 = Desc<double, 2>;
using D3 = Desc<double, 3>;
using D4 = Desc<double, 4>;

#ifdef TET_HELMHOLTZ
#define TET_NAME "tet_helmholtz"
constexpr int kFields = 7;   // g00 g01 g02 g11 g12 g22, mass weight
static const int kComponent[6] = {0, 1, 2, 3, 4, 5};
extern "C" {
void _mlir_ciface_tet_helmholtz(D4*, D2*, D2*, D2*, D2*, D3*, D3*, D4*, D4*, D4*, D4*, D4*, D4*, D4*, D4*, D4*, D4*);
int64_t tet_helmholtz__threads();
}
#else
#define TET_NAME "tet_laplacian"
constexpr int kFields = 9;   // g00 .. g22, row by row
static const int kComponent[9] = {0, 1, 2, 1, 3, 4, 2, 4, 5};
extern "C" {
void _mlir_ciface_tet_laplacian(D4*, D2*, D2*, D2*, D2*, D3*, D3*, D4*, D4*, D4*, D4*, D4*, D4*, D4*, D4*, D4*,
                                D4*, D4*, D4*);
int64_t tet_laplacian__threads();
}
#endif

int main(int argc, char** argv)
{
    using namespace mars::fem;
    constexpr int P = 3, W = P + 1, W3 = W * W * W;
    const long long E = argc > 1 ? std::atoll(argv[1]) : 9;
#ifdef TET_HELMHOLTZ
    const HoTetOps<double> o = buildHoTetOpsNektar<double>(P);
#else
    const HoTetOps<double> o = buildHoTetOps<double>(P);
#endif
    const long long na = o.na, nb = o.nb, nc = o.nc, nq = o.nq;
    std::vector<double> AT((size_t)na * W), AdT((size_t)na * W);
    for (int p = 0; p < W; ++p)
        for (int i = 0; i < na; ++i) {
            AT[(size_t)i * W + p] = o.A[(size_t)p * na + i];
            AdT[(size_t)i * W + p] = o.Ad[(size_t)p * na + i];
        }

    std::mt19937_64 rng(7);
    std::uniform_real_distribution<double> uni(-1.0, 1.0);
    const double nan = std::nan("");
    std::vector<double> u((size_t)E * W3, nan), yref((size_t)E * W3, 0.0), y((size_t)E * W3, nan);
    std::vector<double> fields((size_t)kFields * E * nq);   // field[c][e][point]
    for (long long e = 0; e < E; ++e) {
        double V[4][3] = {{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
        for (auto& v : V)
            for (double& x : v) x += 0.3 * uni(rng);
        const std::vector<double> G = computeHoTetMetric<double>(V, o);
        for (int c = 0; c < (int)(sizeof(kComponent) / sizeof(int)); ++c)
            for (int x = 0; x < nq; ++x) fields[((size_t)c * E + e) * nq + x] = G[(size_t)x * 6 + kComponent[c]];
        for (const auto& m : o.modes) u[(size_t)e * W3 + ((size_t)m[0] * W + m[1]) * W + m[2]] = uni(rng);
#ifdef TET_HELMHOLTZ
        const std::vector<double> Wm = computeHoTetMassWeights<double>(V, o);
        for (int x = 0; x < nq; ++x) fields[((size_t)6 * E + e) * nq + x] = Wm[x];
        applyHoHelmholtzTetElement<double>(o, G.data(), Wm.data(), 1.0, &u[(size_t)e * W3], &yref[(size_t)e * W3]);
#else
        applyHoLaplacianTetElement<double>(o, G.data(), &u[(size_t)e * W3], &yref[(size_t)e * W3]);
#endif
    }

    auto desc2 = [](const std::vector<double>& v, long long r, long long c) {
        double* p = const_cast<double*>(v.data());
        return D2{p, p, 0, {r, c}, {c, 1}};
    };
    auto desc3 = [](const std::vector<double>& v, long long n) {
        double* p = const_cast<double*>(v.data());
        return D3{p, p, 0, {W, W, n}, {W * n, n, 1}};
    };
    auto desc4 = [](const std::vector<double>& v, long long n) {
        double* p = const_cast<double*>(v.data());
        return D4{p, p, 0, {W, W, W, n}, {W * W * n, W * n, n, 1}};
    };
    auto modal = [E](double* p) { return D4{p, p, 0, {E, W, W, W}, {W3, W * W, W, 1}}; };
    auto points = [=](double* p) { return D4{p, p, 0, {E, na, nb, nc}, {nq, nb * nc, nc, 1}}; };
    D4 du = modal(u.data()), dy = modal(y.data());
    D2 dA = desc2(o.A, W, na), dAd = desc2(o.Ad, W, na), dAT = desc2(AT, na, W), dAdT = desc2(AdT, na, W);
    D3 dB = desc3(o.B, nb), dBd = desc3(o.Bd, nb);
    D4 dC = desc4(o.C, nc), dCd = desc4(o.Cd, nc);
    std::vector<D4> dg;
    for (int c = 0; c < kFields; ++c) dg.push_back(points(fields.data() + (size_t)c * E * nq));

    Warp w;
#ifdef TET_HELMHOLTZ
    w.bar.threads = (int)tet_helmholtz__threads();
#else
    w.bar.threads = (int)tet_laplacian__threads();
#endif
    warp = &w;
    for (long long b = 0; b < E; ++b) {   // a block per element covers any launch shape
        std::vector<std::thread> lanes;
        for (int L = 0; L < w.bar.threads; ++L)
            lanes.emplace_back([&, L, b] {
                tlLane = L;
                tlBlock = b;
                tlGrid = E;
#ifdef TET_HELMHOLTZ
                _mlir_ciface_tet_helmholtz(&du, &dA, &dAd, &dAT, &dAdT, &dB, &dBd, &dC, &dCd, &dg[0], &dg[1], &dg[2],
                                           &dg[3], &dg[4], &dg[5], &dg[6], &dy);
#else
                _mlir_ciface_tet_laplacian(&du, &dA, &dAd, &dAT, &dAdT, &dB, &dBd, &dC, &dCd, &dg[0], &dg[1], &dg[2],
                                           &dg[3], &dg[4], &dg[5], &dg[6], &dg[7], &dg[8], &dy);
#endif
            });
        for (auto& t : lanes) t.join();
    }

    double err = 0, scale = 0;
    bool finite = true;
    for (long long e = 0; e < E; ++e)
        for (const auto& m : o.modes) {
            const size_t x = (size_t)e * W3 + ((size_t)m[0] * W + m[1]) * W + m[2];
            if (!std::isfinite(y[x])) finite = false;
            scale = std::max(scale, std::fabs(yref[x]));
            err = std::max(err, std::fabs(y[x] - yref[x]));
        }
    const bool ok = finite && err <= 1e-13 * scale;
    std::printf("%s p=%d, points %lldx%lldx%lld, %lld elements, %d threads per block: max |emulated - host| = %.3e "
                "(scale %.3e)%s\n", TET_NAME, P, na, nb, nc, E, w.bar.threads, err, scale, finite ? "" : ", NONFINITE output");
    std::printf("TET WARP EMULATION (p=%d, vs the hand-written host apply): %s\n", P, ok ? "PASS" : "FAIL");
    return ok ? 0 : 1;
}
