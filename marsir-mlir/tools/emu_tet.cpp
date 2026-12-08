// CPU gate of the scheduled collapsed-tet Laplacian (test/tet_gpu_pipeline.py --cellwise
// --emulate): the emulated kernel on E perturbed affine tets against MARS's hand-written host
// apply, applyHoLaplacianTetElement (backend/distributed/unstructured/fem/mars_ho_laplacian_tet.hpp,
// itself checked against a dense oracle by marsir-compiler/tests/validate_tet.py).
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

extern "C" {
void _mlir_ciface_tet_laplacian(D4*, D2*, D2*, D2*, D2*, D3*, D3*, D4*, D4*, D4*, D4*, D4*, D4*, D4*, D4*, D4*,
                                D4*, D4*, D4*);
int64_t tet_laplacian__threads();
}

int main(int argc, char** argv)
{
    using namespace mars::fem;
    constexpr int P = 3, n = P + 1, W = P + 1, nq = n * n * n, W3 = W * W * W;
    const long long E = argc > 1 ? std::atoll(argv[1]) : 9;
    const HoTetOps<double> o = buildHoTetOps<double>(P);
    std::vector<double> AT(n * n), AdT(n * n);
    for (int p = 0; p < n; ++p)
        for (int i = 0; i < n; ++i) {
            AT[i * n + p] = o.A[p * n + i];
            AdT[i * n + p] = o.Ad[p * n + i];
        }

    std::mt19937_64 rng(7);
    std::uniform_real_distribution<double> uni(-1.0, 1.0);
    const double nan = std::nan("");
    std::vector<double> u((size_t)E * W3, nan), yref((size_t)E * W3, 0.0), y((size_t)E * W3, nan);
    std::vector<double> g9((size_t)9 * E * nq);   // g[c][e][point], c = 3 * row + column
    static const int sym[9] = {0, 1, 2, 1, 3, 4, 2, 4, 5};
    for (long long e = 0; e < E; ++e) {
        double V[4][3] = {{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
        for (auto& v : V)
            for (double& x : v) x += 0.3 * uni(rng);
        const std::vector<double> G = computeHoTetMetric<double>(V, o);
        for (int c = 0; c < 9; ++c)
            for (int x = 0; x < nq; ++x) g9[((size_t)c * E + e) * nq + x] = G[(size_t)x * 6 + sym[c]];
        for (const auto& m : o.modes) u[(size_t)e * W3 + ((size_t)m[0] * W + m[1]) * W + m[2]] = uni(rng);
        applyHoLaplacianTetElement<double>(o, G.data(), &u[(size_t)e * W3], &yref[(size_t)e * W3]);
    }

    auto d2 = [](const std::vector<double>& v) {
        double* p = const_cast<double*>(v.data());
        return D2{p, p, 0, {n, n}, {n, 1}};
    };
    auto d3 = [](const std::vector<double>& v) {
        double* p = const_cast<double*>(v.data());
        return D3{p, p, 0, {W, W, n}, {W * n, n, 1}};
    };
    auto d4 = [](const std::vector<double>& v) {
        double* p = const_cast<double*>(v.data());
        return D4{p, p, 0, {W, W, W, n}, {W * W * n, W * n, n, 1}};
    };
    auto per_element = [E](double* p) { return D4{p, p, 0, {E, n, n, n}, {nq, n * n, n, 1}}; };
    D4 du = per_element(u.data()), dy = per_element(y.data());
    D2 dA = d2(o.A), dAd = d2(o.Ad), dAT = d2(AT), dAdT = d2(AdT);
    D3 dB = d3(o.B), dBd = d3(o.Bd);
    D4 dC = d4(o.C), dCd = d4(o.Cd);
    std::vector<D4> dg;
    for (int c = 0; c < 9; ++c) dg.push_back(per_element(g9.data() + (size_t)c * E * nq));

    Warp w;
    w.bar.threads = (int)tet_laplacian__threads();
    warp = &w;
    for (long long b = 0; b < E; ++b) {   // a block per element covers any launch shape
        std::vector<std::thread> lanes;
        for (int L = 0; L < w.bar.threads; ++L)
            lanes.emplace_back([&, L, b] {
                tlLane = L;
                tlBlock = b;
                tlGrid = E;
                _mlir_ciface_tet_laplacian(&du, &dA, &dAd, &dAT, &dAdT, &dB, &dBd, &dC, &dCd, &dg[0], &dg[1], &dg[2],
                                           &dg[3], &dg[4], &dg[5], &dg[6], &dg[7], &dg[8], &dy);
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
    std::printf("tet p=%d, %lld elements, %d threads per block: max |emulated - host| = %.3e (scale %.3e)%s\n", P, E,
                w.bar.threads, err, scale, finite ? "" : ", NONFINITE output");
    std::printf("TET WARP EMULATION (p=%d, vs the hand-written host apply): %s\n", P, ok ? "PASS" : "FAIL");
    return ok ? 0 : 1;
}
