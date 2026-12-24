// Synthetic stencil check. A star with 16 cells sharing only a vertex
// exercises all 48 incidences and more than the old 625 candidate slots.
#include <algorithm>
#include <array>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>
#include "backend/distributed/unstructured/fem/mars_hex_ddt_stencil.hpp"
#if defined(__CUDACC__) || defined(__HIPCC__)
#include "backend/distributed/unstructured/fem/mars_hex_ddt.hpp"
#include <thrust/host_vector.h>
#endif

namespace
{
using Key = uint64_t;
using Stencil = mars::fem::HexDdtStencil<Key>;
constexpr int lr[] = {0,1, 1,2, 2,3, 0,3, 4,5, 5,6, 6,7, 4,7, 0,4, 1,5, 2,6, 3,7};

void check(bool pass)
{
    if (!pass) throw std::runtime_error("Hex8 pressure stencil mismatch");
}

// Two cells contribute to the same edge, but their local orientations
// are opposite. Its signed area is (4,-2,-2), so the missing term is 24/8.
void ghostEdge()
{
    std::vector<Key> c{0,1, 1,0, 2,2, 3,3, 4,4, 5,5, 6,6, 7,7};
    std::vector<Key> offsets{0,2}, cells{0,1};
    std::vector<int> ids{0};
    std::vector<uint8_t> owned(8, 1);
    std::vector<double> mass(8, 2), x(24), y(24), z(24);
    owned[1] = 0;
    x[0] = 2;
    z[0] = 2;
    x[12] = -2;
    y[12] = 2;
    z[12] = 4;
#if defined(__CUDACC__) || defined(__HIPCC__)
    thrust::device_vector<Key> dc(c), off(offsets), idx(cells);
    thrust::device_vector<int> dof(ids);
    thrust::device_vector<uint8_t> own(owned);
    thrust::device_vector<double> ax(x), ay(y), az(z), m(mass), diag(1, 1.);
    auto ptr = [](auto& v) { return thrust::raw_pointer_cast(v.data()); };
    Stencil stencil{{}, ptr(off), ptr(idx), ptr(dof)};
    for (int k = 0; k < 8; ++k) stencil.conn[k] = ptr(dc) + 2*k;
    thrust::device_vector<double> local(1);
    for (int trial = 0; trial < 3; ++trial)
    {
        int pin = trial == 0 ? 0 : -1;
        local[0] = trial == 2 ? 0. : 1.;
        mars::fem::addHexGhostDiagonalKernel<<<1, 32>>>(
            stencil, 1, ptr(ax), ptr(ay), ptr(az), ptr(own), ptr(m), 1, pin, ptr(dof), ptr(local), ptr(diag));
        cudaCheckError();
        cudaCheckCall(cudaDeviceSynchronize());
        check(diag[0] == (trial == 0 ? 1. : trial == 1 ? 4. : 3.));
    }
#else
    Stencil stencil{{}, offsets.data(), cells.data(), ids.data()};
    for (int k = 0; k < 8; ++k) stencil.conn[k] = c.data() + 2*k;
    auto term = [&]() { return stencil.ghostDiagonal(0, lr, owned.data(), mass.data(), x.data(), y.data(), z.data()); };
    check(term() == 3.);
    owned[1] = 1;
    check(term() == 0.);
#endif
}

void star(int cells)
{
    int n = 1 + 7 * cells;
    std::vector<Key> c(8 * cells), offsets(n + 1), list;
    std::vector<int> id(n);
    std::iota(id.begin(), id.end(), 0);
    std::vector<double> x(12 * cells), y(x.size()), z(x.size()), mass(n, 1);
    std::vector<uint8_t> owned(n, 1);
    std::vector<int> active{0};
    std::vector<double> d(n);
    // Only the x component at the common velocity node is nonzero.
    // D then has one nonzero column, so the expected matrix is d d^T / 2.
    mass[0] = 2;
    for (int e = 0; e < cells; ++e)
    {
        list.push_back(e);
        for (int k = 1; k < 8; ++k) c[k * cells + e] = 7 * e + k;
        for (int f : {0, 3, 8})
        {
            int other = int(c[lr[2*f+1] * cells + e]);
            active.push_back(other);
            x[12*e + f] = 2 * (e + f + 1);
            d[0] += x[12*e + f] / 2;
            d[other] -= x[12*e + f] / 2;
        }
    }
    // Isolate the contribution through the central velocity node.
    std::fill(offsets.begin() + 1, offsets.end(), cells);
    bool overflow = cells > 16;
    std::vector<double> result(n*n, 0);
#if defined(__CUDACC__) || defined(__HIPCC__)
    thrust::device_vector<Key> dc(c), off(offsets), idx(list);
    thrust::device_vector<int> ids(id), rows(n + 1), cols, diag(n);
    thrust::device_vector<double> ax(x), ay(y), az(z), m(mass);
    thrust::device_vector<uint8_t> own(owned);
    auto ptr = [](auto& v) { return thrust::raw_pointer_cast(v.data()); };
    Stencil stencil{{}, ptr(off), ptr(idx), ptr(ids)};
    for (int k = 0; k < 8; ++k) stencil.conn[k] = ptr(dc) + k*cells;
    cudaStream_t stream;
    cudaCheckCall(cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking));
    int nnz = mars::fem::buildHexDDTSparsity(stencil, n, n, ptr(rows),
        [&](int size) { cols.resize(size); return ptr(cols); }, ptr(diag), stream);
    cudaCheckCall(cudaStreamDestroy(stream));
    if (overflow) { check(nnz == -1 && cols.empty()); return; }
    check(nnz == int(active.size()*active.size()) + n - int(active.size()));
    thrust::device_vector<double> val(nnz, 0);
    mars::fem::assembleDDTPerNodeKernel<<<1, 256>>>(stencil, n, ptr(ax), ptr(ay), ptr(az),
        ptr(own), ptr(m), n, ptr(rows), ptr(cols), ptr(val));
    cudaCheckError();
    cudaCheckCall(cudaDeviceSynchronize());
    thrust::host_vector<int> rp(rows), ci(cols), dp(diag);
    thrust::host_vector<double> values(val);
    check(rp[0] == 0 && rp[n] == nnz);
    for (int i = 0; i < n; ++i)
    {
        check(rp[i] <= dp[i] && dp[i] < rp[i+1] && ci[dp[i]] == i);
        for (int j = rp[i]; j < rp[i+1]; ++j)
        {
            check(ci[j] >= 0 && ci[j] < n && (j == rp[i] || ci[j-1] < ci[j]));
            result[i*n + ci[j]] = values[j];
        }
    }
#else
    Stencil stencil{{}, offsets.data(), list.data(), id.data()};
    for (int k = 0; k < 8; ++k) stencil.conn[k] = c.data() + k*cells;
    int ids[mars::fem::hexDdtMaxFaces + 1];
    int count = stencil.support(0, lr, ids);
    if (overflow) { check(count == -1); return; }
    check(count == int(active.size()) && std::is_permutation(active.begin(), active.end(), ids));
    stencil.assemble(0, lr, owned.data(), n, mass.data(), x.data(), y.data(), z.data(),
                     [&](int r, int col, double v) { result[r*n + col] += v; });
    id[1] = 0;
    id[3] = -1;
    check(stencil.support(0, lr, ids) == count - 2);
#endif
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) check(result[i*n+j] == d[i]*d[j]/2);
}
} // namespace

int main()
{
    ghostEdge();
    for (int n : {1, 8, 12, 16, 17}) star(n);
    std::cout << "PASS: Hex8 DDT stencil\n";
}
