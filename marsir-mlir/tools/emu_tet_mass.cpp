// Check the scheduled BP1 kernel against the analytic norms of the orthogonal
// modes. Each affine tet has a different Jacobian; padding in the input is NaN.
#include "emu_warp_runtime.h"
#include "../../backend/distributed/unstructured/fem/mars_ho_tet_basis.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <thread>
#include <vector>

using D2 = Desc<double, 2>;
using D3 = Desc<double, 3>;
using D4 = Desc<double, 4>;
extern "C" void _mlir_ciface_tet_mass(D4*, D2*, D2*, D3*, D4*, D4*, D4*);
extern "C" int64_t tet_mass__threads();

int main(int argc, char** argv) {
    constexpr int p = 3, n = p + 1, volume = n*n*n;
    const int elements = argc > 1 ? std::atoi(argv[1]) : 9;
    if (elements < 1) return 1;
    auto op = mars::fem::buildHoTetOps<double>(p);
    std::vector<double> at(n*n), u(elements*volume, NAN), y(u), weight(u), expected(u);
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i) at[i*n+j] = op.A[j*n+i];
    for (int e = 0; e < elements; ++e) {
        const double det = 0.8 + 0.13*e;
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                for (int k = 0; k < n; ++k)
                    weight[e*volume+(i*n+j)*n+k] = det * op.ga.w[i]*op.gb.w[j]*op.gc.w[k]/64;
        for (auto [i,j,k] : op.modes) {
            const int slot = e*volume+(i*n+j)*n+k;
            u[slot] = std::cos(0.2*slot);
            expected[slot] = det*u[slot]/((2*i+1)*(2*i+2*j+2)*(2*i+2*j+2*k+3));
        }
    }
    auto batch = [elements](double* buf) {
        return D4{buf, buf, 0, {elements,n,n,n}, {volume,n*n,n,1}};
    };
    auto du = batch(u.data()), dy = batch(y.data()), dg = batch(weight.data());
    D2 a{op.A.data(),op.A.data(),0,{n,n},{n,1}}, t{at.data(),at.data(),0,{n,n},{n,1}};
    D3 b{op.B.data(),op.B.data(),0,{n,n,n},{n*n,n,1}};
    D4 c{op.C.data(),op.C.data(),0,{n,n,n,n},{volume,n*n,n,1}};
    Warp state;
    state.bar.threads = static_cast<int>(tet_mass__threads());
    warp = &state;
    // One block per element covers any packing chosen by the scheduler.
    for (int block = 0; block < elements; ++block) {
        std::vector<std::thread> lanes;
        for (int lane = 0; lane < state.bar.threads; ++lane) {
            lanes.emplace_back([&, lane, block] {
                tlLane = lane;
                tlBlock = block;
                tlGrid = elements;
                _mlir_ciface_tet_mass(&du,&a,&t,&b,&c,&dg,&dy);
            });
        }
        for (auto& thread : lanes) thread.join();
    }
    double error = 0;
    for (size_t i = 0; i < y.size(); ++i) {
        if (std::isnan(expected[i])) continue;
        if (!std::isfinite(y[i])) return 1;
        error = std::max(error, std::abs(y[i]-expected[i]));
    }
    bool pass = error < 1e-13;
    std::printf("tet BP1 warp emulation, %d elements, max error %.3e: %s\n", elements, error, pass ? "PASS" : "FAIL");
    return pass ? 0 : 1;
}
