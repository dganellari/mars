#pragma once

#include "mars_element_traits.hpp"
#include "mars_sparse_matrix.hpp"
#include "mars_sparsity_builder.hpp"
#include "../utils/mars_domain_utils.hpp"
#include "../utils/mars_gpu_reduce.hpp"
#include <iomanip>
#include <type_traits>

namespace mars::fem
{
template<class KeyType, class RealType>
__global__ void assembleDDTPerNodeKernel(HexDdtStencil<KeyType> stencil, size_t nodes,
                                         const RealType* ax, const RealType* ay, const RealType* az,
                                         const uint8_t* owned, const RealType* mass, int ownedDofs,
                                         const int* rowPtr, const int* colInd, RealType* values)
{
    size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= nodes) return;
    stencil.assemble(i, d_hexLRSCV, owned, ownedDofs, mass, ax, ay, az,
                     [=](int r, int c, RealType value) {
                         atomicAddSparseEntry(values, colInd, rowPtr[r], rowPtr[r + 1], c, value);
                     });
}

template<class RealType>
struct HexDdtStats
{
    int empty, missing, zero, negative, firstEmpty, firstMissing;
    RealType low, high;
};

// Keep the existing rank-zero diagnostic without copying the matrix to the host.
template<class RealType>
void checkHexDDTDiagonal(int n, const int* rows, const int* diag, const RealType* values)
{
    using Stats = HexDdtStats<RealType>;
    Stats init{0, 0, 0, 0, n, n, RealType(1e30), RealType(-1e30)};
    auto first = thrust::make_counting_iterator(0);
    auto stats = mars::transformReduce(first, first + n,
        [=] __device__(int i) -> Stats {
            Stats t = init;
            if (rows[i] == rows[i + 1]) { t.empty = 1; t.firstEmpty = i; }
            else if (diag[i] < 0) { t.missing = 1; t.firstMissing = i; }
            else
            {
                t.low = t.high = values[diag[i]];
                t.zero = t.low == 0;
                t.negative = t.low < 0;
            }
            return t;
        }, init, [] __host__ __device__(Stats a, Stats b) -> Stats {
            return {a.empty + b.empty, a.missing + b.missing, a.zero + b.zero, a.negative + b.negative,
                    a.firstEmpty < b.firstEmpty ? a.firstEmpty : b.firstEmpty,
                    a.firstMissing < b.firstMissing ? a.firstMissing : b.firstMissing,
                    a.low < b.low ? a.low : b.low, a.high > b.high ? a.high : b.high};
        });
    std::cout << "  [DDT-health] emptyRows=" << stats.empty << " missingDiag=" << stats.missing
              << " zeroDiag=" << stats.zero << " negDiag=" << stats.negative
              << " diag range=[" << stats.low << ", " << stats.high << "]\n";
    if (stats.empty) std::cout << "    first empty row: " << stats.firstEmpty << "\n";
    if (stats.missing) std::cout << "    first missing-diag row: " << stats.firstMissing << "\n";
}

template<class KeyType, class Stepper, class Connectivity>
HexDdtStencil<KeyType> hexDdtStencil(Stepper& s, const Connectivity& conn)
{
    return {
        {std::get<0>(conn).data(), std::get<1>(conn).data(), std::get<2>(conn).data(), std::get<3>(conn).data(),
         std::get<4>(conn).data(), std::get<5>(conn).data(), std::get<6>(conn).data(), std::get<7>(conn).data()},
        s.domain.getNodeToElementOffsets().data(), s.domain.getNodeToElementList().data(), s.d_node_to_dof.data()};
}

template<class KeyType, class RealType>
__global__ void addHexGhostDiagonalKernel(HexDdtStencil<KeyType> graph, size_t nodes,
                                          const RealType* ax, const RealType* ay, const RealType* az,
                                          const uint8_t* owned, const RealType* mass, int ownedDofs, int pin,
                                          const int* position, const RealType* values, RealType* diag)
{
    size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= nodes || owned[i] != 1) return;
    int row = graph.dof[i];
    if (row < 0 || row >= ownedDofs || row == pin) return;
    // Apply the fallback only after the contributions from both sides are known.
    RealType local = position[row] >= 0 ? values[position[row]] : RealType(0);
    RealType value = local + graph.ghostDiagonal(i, d_hexLRSCV, owned, mass, ax, ay, az);
    diag[row] = value > RealType(1e-30) ? value : RealType(1);
}

// The pin is an identity row in the matrix-free apply, even when the
// assembled matrix keeps the original diagonal for AMG.
template<class RealType>
__global__ void extractDdtDiagonal(const int* position, const RealType* values, RealType* diag,
                                   int rows, int pin)
{
    int row = blockIdx.x * blockDim.x + threadIdx.x;
    if (row >= rows) return;
    int k = position[row];
    RealType value = k >= 0 ? values[k] : RealType(0);
    diag[row] = row != pin && value > RealType(1e-30) ? value : RealType(1);
}

template<class KeyType, class RealType, class ElementTag, class Stepper, class Connectivity>
void cacheDdtDiagonal(Stepper& s, const Connectivity& conn, const uint8_t* owned, int pin)
{
    s.d_diagDDT.resize(s.numOwnedDofs);
    if (!s.numOwnedDofs) return;
    int blocks = (s.numOwnedDofs + s.blockSize - 1) / s.blockSize;
    extractDdtDiagonal<<<blocks, s.blockSize>>>(s.d_diagPtrDDT.data(), s.d_valuesDDT.data(),
                                               s.d_diagDDT.data(), s.numOwnedDofs, pin);
    cudaCheckError();
    // Assembled rows include only locally owned velocities. The matrix-free
    // cavity solve uses the complete D M^-1 D^T, including ghost velocities.
    if constexpr (std::is_same_v<ElementTag, HexTag>)
    {
        if (s.numRanks > 1 && s.solverKind == decltype(s.solverKind)::CG &&
            s.pressureSolve == decltype(s.pressureSolve)::DDT && s.bcKind == Stepper::BCKind::Cavity)
        {
            int nodeBlocks = int((s.nodeCount + s.blockSize - 1) / s.blockSize);
            addHexGhostDiagonalKernel<<<nodeBlocks, s.blockSize>>>(
                hexDdtStencil<KeyType>(s, conn), s.nodeCount, s.d_areaVec_x.data(), s.d_areaVec_y.data(),
                s.d_areaVec_z.data(), owned, s.d_massNode.data(), s.numOwnedDofs, pin,
                s.d_diagPtrDDT.data(), s.d_valuesDDT.data(), s.d_diagDDT.data());
            cudaCheckError();
        }
    }
    cudaCheckCall(cudaStreamSynchronize(0));
}

template<class KeyType, class RealType, class Stepper, class Connectivity>
void setupHexDDT(Stepper& s, const Connectivity& conn, const uint8_t* owned)
{
    auto stencil = hexDdtStencil<KeyType>(s, conn);
    s.d_rowPtrDDT.resize(size_t(s.numTotalDofs) + 1);
    s.d_diagPtrDDT.resize(s.numTotalDofs);
    s.nnzDDT = buildHexDDTSparsity(stencil, s.nodeCount, s.numTotalDofs, s.d_rowPtrDDT.data(),
        [&](int nnz) {
            s.d_colIndDDT.resize(nnz);
            return s.d_colIndDDT.data();
        }, s.d_diagPtrDDT.data(), 0);
    if (s.nnzDDT < 0)
    {
        std::cerr << "Hex8 DDT setup failed on rank " << s.rank << ": ";
        if (s.nnzDDT == -1) std::cerr << "more than " << hexDdtMaxFaces << " incident surfaces at a node\n";
        else if (s.nnzDDT == -2) std::cerr << "CSR exceeds the 32-bit index range\n";
        else std::cerr << "GPU error during sparsity construction\n";
        mars::abortAllRanks(EXIT_FAILURE);
    }

    s.d_valuesDDT.resize(s.nnzDDT);
    if (!s.nnzDDT) return;
    cudaCheckCall(cudaMemsetAsync(s.d_valuesDDT.data(), 0, size_t(s.nnzDDT) * sizeof(RealType), 0));
    int blocks = int((s.nodeCount + s.blockSize - 1) / s.blockSize);
    assembleDDTPerNodeKernel<<<blocks, s.blockSize>>>(
        stencil, s.nodeCount, s.d_areaVec_x.data(), s.d_areaVec_y.data(), s.d_areaVec_z.data(),
        owned, s.d_massNode.data(), s.numOwnedDofs, s.d_rowPtrDDT.data(), s.d_colIndDDT.data(), s.d_valuesDDT.data());
    cudaCheckError();
    cudaCheckCall(cudaStreamSynchronize(0));
    if (s.rank == 0 && s.numOwnedDofs)
        checkHexDDTDiagonal(s.numOwnedDofs, s.d_rowPtrDDT.data(), s.d_diagPtrDDT.data(), s.d_valuesDDT.data());

    // Optional regularization of the constant pressure mode before pinning.
    const char* shift = std::getenv("MARS_DDT_DIAG_SHIFT");
    RealType eps = shift ? RealType(std::atof(shift)) : RealType(0);
    if (eps > RealType(0))
    {
        auto first = thrust::make_counting_iterator(0);
        thrust::for_each(thrust::device, first, first + s.numOwnedDofs,
            [diag = s.d_diagPtrDDT.data(), values = s.d_valuesDDT.data(), eps] __device__(int i) {
                if (diag[i] >= 0) values[diag[i]] += eps;
            });
        if (s.rank == 0)
            std::cout << "  [DDT] diagonal shift A := A + " << std::scientific << eps
                      << " * I (Hypre SPD regularization)\n" << std::defaultfloat;
    }
}
} // namespace mars::fem
