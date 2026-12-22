#pragma once

#include "../utils/mars_gpu_runtime.hpp"
#include "../utils/mars_domain_utils.hpp"
#include <thrust/device_vector.h>
#include <thrust/fill.h>
#include <thrust/for_each.h>
#include <thrust/scan.h>
#include <thrust/sort.h>
#include <thrust/unique.h>
#include <thrust/transform_reduce.h>
#include <thrust/iterator/counting_iterator.h>
#include <thrust/remove.h>
#include <thrust/binary_search.h>
#include <thrust/distance.h>
#include <thrust/execution_policy.h>
#include "../utils/mars_gpu_thrust.hpp"
#include <cstdlib>
#include <string>
#include <iostream>
#include <iomanip>
#include "mars_cvfem_utils.hpp"
#include "mars_hex_ddt_stencil.hpp"
#include <limits>
#include <thrust/for_each.h>
#include <thrust/fill.h>
#include <thrust/iterator/counting_iterator.h>
#include <thrust/iterator/zip_iterator.h>

namespace mars {
namespace fem {

// Distinct-neighbour (1-ring) cap for the tet DDT / FemGram sparsity. REAL
// unstructured tet interior nodes reach valence 40-70+, so the old cap of 48
// silently dropped columns -> a near-singular A_fem = D M^-1 D^T. 96 covers
// realistic tet valence with margin. The edge-list kernel and its host caller
// MUST use the SAME value (the kernel allocates a register array of this size
// and the caller allocates (cap+1)^2 candidate edge slots per node before the
// sort+unique), so it lives here as one macro shared by both. NOTE the slot
// budget grows as cap^2 -- 96 -> 97^2=9409 slots/node of TEMPORARY setup VRAM
// (freed after the build); do not raise without weighing that. Overflow past
// this cap is now COUNTED and reported (not silently dropped) by
// buildDDTSparsityTet, so a too-small cap can never again be silent.
#ifndef MARS_DDT_TET_MAX_OTHERS
#define MARS_DDT_TET_MAX_OTHERS 96
#endif

// Forward declare the kernel (defined below as free function)
template<typename KeyType>
__global__ void buildSparsityEdgeListKernel(
    const KeyType* __restrict__ conn0,
    const KeyType* __restrict__ conn1,
    const KeyType* __restrict__ conn2,
    const KeyType* __restrict__ conn3,
    const KeyType* __restrict__ conn4,
    const KeyType* __restrict__ conn5,
    const KeyType* __restrict__ conn6,
    const KeyType* __restrict__ conn7,
    const int* __restrict__ nodeToDof,
    size_t numElements,
    int* edgeListRow,
    int* edgeListCol);

// GPU-based CSR sparsity pattern builder for CVFEM hex elements
template<typename KeyType>
class CvfemSparsityBuilder {
public:
    // Build reduced sparsity pattern (7 NNZ/row) from element connectivity
    // Returns number of non-zeros
    // If d_diagPtr is provided, also computes diagonal positions for each row
    //
    // At runtime, MARS_SPARSITY_CUB=1 selects the CUB-backed implementation
    // (radix sort on packed (row,col) keys; faster on large nnz). Default is
    // the original thrust-based path until CUB is validated bit-exact.
    static int buildGraphSparsity(
        const KeyType* d_conn0,
        const KeyType* d_conn1,
        const KeyType* d_conn2,
        const KeyType* d_conn3,
        const KeyType* d_conn4,
        const KeyType* d_conn5,
        const KeyType* d_conn6,
        const KeyType* d_conn7,
        size_t numElements,
        const int* d_nodeToDof,
        int numDofs,
        int* d_rowPtr,
        int* d_colInd,
        int* d_diagPtr = nullptr,
        cudaStream_t stream = 0);

    // CUB-backed implementation. Same I/O contract as buildGraphSparsity.
    // Internal differences:
    //   - Packs (row, col) into uint64_t (row in high 32, col in low 32)
    //   - cub::DeviceRadixSort::SortKeys on uint64_t (bulk-typed, faster than
    //     thrust comparator sort over zip<int,int>)
    //   - cub::DeviceSelect::Unique to dedupe
    //   - Histogram via thrust::for_each + atomicAdd (fastest in practice;
    //     CUB DeviceHistogram has worse perf for sparse-row distributions)
    //   - cub::DeviceScan::ExclusiveSum for rowPtr
    static int buildGraphSparsityCub(
        const KeyType* d_conn0,
        const KeyType* d_conn1,
        const KeyType* d_conn2,
        const KeyType* d_conn3,
        const KeyType* d_conn4,
        const KeyType* d_conn5,
        const KeyType* d_conn6,
        const KeyType* d_conn7,
        size_t numElements,
        const int* d_nodeToDof,
        int numDofs,
        int* d_rowPtr,
        int* d_colInd,
        int* d_diagPtr = nullptr,
        cudaStream_t stream = 0);

    // Full sparsity pattern (27 NNZ/row): every (i,j) pair within each
    // hex8's 8 nodes contributes a NNZ entry. Required when assembling
    // with assembleFull (full element-local 8x8 stiffness).
    static int buildFullSparsity(
        const KeyType* d_conn0,
        const KeyType* d_conn1,
        const KeyType* d_conn2,
        const KeyType* d_conn3,
        const KeyType* d_conn4,
        const KeyType* d_conn5,
        const KeyType* d_conn6,
        const KeyType* d_conn7,
        size_t numElements,
        const int* d_nodeToDof,
        int numDofs,
        int* d_rowPtr,
        int* d_colInd,
        int* d_diagPtr = nullptr,
        cudaStream_t stream = 0);

    // DDT sparsity pattern for A = D M^-1 D^T. The per-node M^-1 step in
    // applyDDTPerNode couples ANY pair of nodes (r, c) that are face-neighbours
    // through SOME shared intermediate node i -- even if r and c live in
    // DIFFERENT hex elements. buildFullSparsity only emits intra-element
    // pairs (corners of the same hex), so it MISSES the cross-element 2-hop
    // pairs that the assembler kernel writes; those writes get silently
    // dropped by atomicAddSparseEntry's binary search.
    //
    // This builder emits all pairs (r, c) such that there exists an
    // intermediate node i with: r is i itself OR r is a face-neighbour of i
    // in SOME element containing i, AND c is i itself OR c is a face-neighbour
    // of i in (possibly a DIFFERENT) element containing i.
    //
    // Requires the node->element CSR built by ElementDomain::buildNodeToElementMap.
    // numNodes is the local node count on this rank (incl. ghosts).
    // Errors: -1 for too many incident faces, -2 for 32-bit CSR overflow, -3 for a GPU failure.
    static int buildDDTSparsity(
        const KeyType* d_conn0,
        const KeyType* d_conn1,
        const KeyType* d_conn2,
        const KeyType* d_conn3,
        const KeyType* d_conn4,
        const KeyType* d_conn5,
        const KeyType* d_conn6,
        const KeyType* d_conn7,
        size_t numElements,
        size_t numNodes,
        const KeyType* d_nodeToElemOffsets,
        const KeyType* d_nodeToElemList,
        const int* d_nodeToDof,
        int numDofs,
        int* d_rowPtr,
        int* d_colInd,
        int* d_diagPtr = nullptr,
        cudaStream_t stream = 0);

    // Tet4 variant of buildDDTSparsity. Same node-driven two-hop pattern, but
    // tet has 4 corners and 6 SCS edges (d_tetLRSCV), so the per-corner
    // incidence table and the per-node neighbour budget differ. Tet meshes have
    // much higher vertex valence than hex, so the neighbour cap is larger.
    // Takes only 4 connectivity columns (tet has no conn4..conn7).
    static int buildDDTSparsityTet(
        const KeyType* d_conn0,
        const KeyType* d_conn1,
        const KeyType* d_conn2,
        const KeyType* d_conn3,
        size_t numElements,
        size_t numNodes,
        const KeyType* d_nodeToElemOffsets,
        const KeyType* d_nodeToElemList,
        const int* d_nodeToDof,
        int numDofs,
        int* d_rowPtr,
        int* d_colInd,
        int* d_diagPtr = nullptr,
        cudaStream_t stream = 0);
};

// GPU kernel implementation (free function)
template<typename KeyType>
__global__ void buildSparsityEdgeListKernel(
    const KeyType* __restrict__ conn0,
    const KeyType* __restrict__ conn1,
    const KeyType* __restrict__ conn2,
    const KeyType* __restrict__ conn3,
    const KeyType* __restrict__ conn4,
    const KeyType* __restrict__ conn5,
    const KeyType* __restrict__ conn6,
    const KeyType* __restrict__ conn7,
    const int* __restrict__ nodeToDof,
    size_t numElements,
    int* edgeListRow,
    int* edgeListCol)
{
    size_t e = blockIdx.x * blockDim.x + threadIdx.x;
    if (e >= numElements) return;

    KeyType nodes[8];
    nodes[0] = conn0[e];
    nodes[1] = conn1[e];
    nodes[2] = conn2[e];
    nodes[3] = conn3[e];
    nodes[4] = conn4[e];
    nodes[5] = conn5[e];
    nodes[6] = conn6[e];
    nodes[7] = conn7[e];

    // Each element contributes 12 SCS edges
    for (int scs = 0; scs < 12; ++scs) {
        int nodeL = d_hexLRSCV[scs * 2];
        int nodeR = d_hexLRSCV[scs * 2 + 1];

        int dofL = nodeToDof[nodes[nodeL]];
        int dofR = nodeToDof[nodes[nodeR]];

        size_t edgeIdx = e * 12 + scs;

        // Store both directions (L->R and R->L)
        if (dofL >= 0 && dofR >= 0) {
            edgeListRow[edgeIdx * 2] = dofL;
            edgeListCol[edgeIdx * 2] = dofR;
            edgeListRow[edgeIdx * 2 + 1] = dofR;
            edgeListCol[edgeIdx * 2 + 1] = dofL;
        } else {
            edgeListRow[edgeIdx * 2] = -1;
            edgeListCol[edgeIdx * 2] = -1;
            edgeListRow[edgeIdx * 2 + 1] = -1;
            edgeListCol[edgeIdx * 2 + 1] = -1;
        }
    }
}

// Runtime dispatch: env MARS_SPARSITY_CUB=1 selects CUB path.
namespace mars_sparsity_detail {
inline bool useCubSparsity()
{
    static const bool on = []() {
        const char* e = std::getenv("MARS_SPARSITY_CUB");
        return e != nullptr && std::string(e) != "0";
    }();
    return on;
}
}

template<typename KeyType>
int CvfemSparsityBuilder<KeyType>::buildGraphSparsity(
    const KeyType* d_conn0,
    const KeyType* d_conn1,
    const KeyType* d_conn2,
    const KeyType* d_conn3,
    const KeyType* d_conn4,
    const KeyType* d_conn5,
    const KeyType* d_conn6,
    const KeyType* d_conn7,
    size_t numElements,
    const int* d_nodeToDof,
    int numDofs,
    int* d_rowPtr,
    int* d_colInd,
    int* d_diagPtr,
    cudaStream_t stream)
{
    if (mars_sparsity_detail::useCubSparsity()) {
        return buildGraphSparsityCub(
            d_conn0, d_conn1, d_conn2, d_conn3,
            d_conn4, d_conn5, d_conn6, d_conn7,
            numElements, d_nodeToDof, numDofs,
            d_rowPtr, d_colInd, d_diagPtr, stream);
    }

    // Build edge list (each element contributes 24 edges: 12 SCS * 2 directions)
    size_t numEdges = numElements * 12 * 2;
    thrust::device_vector<int> d_edgeRow(numEdges);
    thrust::device_vector<int> d_edgeCol(numEdges);

    int blockSize = 256;
    int numBlocks = (numElements + blockSize - 1) / blockSize;
    buildSparsityEdgeListKernel<<<numBlocks, blockSize, 0, stream>>>(
        d_conn0, d_conn1, d_conn2, d_conn3,
        d_conn4, d_conn5, d_conn6, d_conn7,
        d_nodeToDof,
        numElements,
        thrust::raw_pointer_cast(d_edgeRow.data()),
        thrust::raw_pointer_cast(d_edgeCol.data())
    );

    // Add diagonal entries
    thrust::device_vector<int> d_diagRow(numDofs);
    thrust::device_vector<int> d_diagCol(numDofs);
    thrust::sequence(thrust::device, d_diagRow.begin(), d_diagRow.end());
    thrust::sequence(thrust::device, d_diagCol.begin(), d_diagCol.end());

    // Merge edges and diagonals
    thrust::device_vector<int> d_allRow(numEdges + numDofs);
    thrust::device_vector<int> d_allCol(numEdges + numDofs);
    thrust::copy(thrust::device, d_edgeRow.begin(), d_edgeRow.end(), d_allRow.begin());
    thrust::copy(thrust::device, d_diagRow.begin(), d_diagRow.end(), d_allRow.begin() + numEdges);
    thrust::copy(thrust::device, d_edgeCol.begin(), d_edgeCol.end(), d_allCol.begin());
    thrust::copy(thrust::device, d_diagCol.begin(), d_diagCol.end(), d_allCol.begin() + numEdges);

    // Remove invalid entries (-1)
    auto new_end = thrust::remove_if(
        thrust::device,
        thrust::make_zip_iterator(thrust::make_tuple(d_allRow.begin(), d_allCol.begin())),
        thrust::make_zip_iterator(thrust::make_tuple(d_allRow.end(), d_allCol.end())),
        [] __device__ (const thrust::tuple<int, int>& t) {
            return thrust::get<0>(t) < 0;
        }
    );

    size_t validEntries = thrust::distance(
        thrust::make_zip_iterator(thrust::make_tuple(d_allRow.begin(), d_allCol.begin())),
        new_end
    );
    d_allRow.resize(validEntries);
    d_allCol.resize(validEntries);

    // Sort by (row, col)
    thrust::sort(
        thrust::device,
        thrust::make_zip_iterator(thrust::make_tuple(d_allRow.begin(), d_allCol.begin())),
        thrust::make_zip_iterator(thrust::make_tuple(d_allRow.end(), d_allCol.end()))
    );

    // Remove duplicates
    auto unique_end = thrust::unique(
        thrust::device,
        thrust::make_zip_iterator(thrust::make_tuple(d_allRow.begin(), d_allCol.begin())),
        thrust::make_zip_iterator(thrust::make_tuple(d_allRow.end(), d_allCol.end()))
    );

    int nnz = thrust::distance(
        thrust::make_zip_iterator(thrust::make_tuple(d_allRow.begin(), d_allCol.begin())),
        unique_end
    );
    d_allRow.resize(nnz);
    d_allCol.resize(nnz);

    // Build CSR rowPtr using histogram approach
    // First count entries per row
    thrust::device_vector<int> d_rowCounts(numDofs, 0);
    thrust::for_each(
        thrust::device,
        d_allRow.begin(), d_allRow.end(),
        [counts = thrust::raw_pointer_cast(d_rowCounts.data())] __device__ (int row) {
            atomicAdd(&counts[row], 1);
        }
    );

    // Exclusive prefix sum to get row pointers
    thrust::device_vector<int> d_rowPtrTemp(numDofs + 1);
    thrust::exclusive_scan(thrust::device, d_rowCounts.begin(), d_rowCounts.end(), d_rowPtrTemp.begin());
    // Set last element
    int lastCount, lastPtr;
    cudaMemcpy(&lastCount, thrust::raw_pointer_cast(d_rowCounts.data() + numDofs - 1), sizeof(int), cudaMemcpyDeviceToHost);
    cudaMemcpy(&lastPtr, thrust::raw_pointer_cast(d_rowPtrTemp.data() + numDofs - 1), sizeof(int), cudaMemcpyDeviceToHost);
    int finalVal = lastPtr + lastCount;
    cudaMemcpy(thrust::raw_pointer_cast(d_rowPtrTemp.data() + numDofs), &finalVal, sizeof(int), cudaMemcpyHostToDevice);

    // Copy results
    cudaMemcpy(d_rowPtr, thrust::raw_pointer_cast(d_rowPtrTemp.data()),
               (numDofs + 1) * sizeof(int), cudaMemcpyDeviceToDevice);

    if (d_colInd != nullptr) {
        cudaMemcpy(d_colInd, thrust::raw_pointer_cast(d_allCol.data()),
                   nnz * sizeof(int), cudaMemcpyDeviceToDevice);
    }

    // Compute diagonal positions if requested
    // For each row r, find position k where colInd[k] == r
    if (d_diagPtr != nullptr && d_colInd != nullptr) {
        // Launch kernel to find diagonal positions
        thrust::for_each(
            thrust::device,
            thrust::make_counting_iterator(0),
            thrust::make_counting_iterator(numDofs),
            [rowPtr = d_rowPtr, colInd = d_colInd, diagPtr = d_diagPtr] __device__ (int row) {
                int start = rowPtr[row];
                int end = rowPtr[row + 1];
                // Binary search for diagonal (columns are sorted)
                int lo = start, hi = end;
                while (lo < hi) {
                    int mid = (lo + hi) / 2;
                    if (colInd[mid] < row) {
                        lo = mid + 1;
                    } else {
                        hi = mid;
                    }
                }
                // lo should now point to the diagonal
                diagPtr[row] = lo;
            }
        );
    }

    return nnz;
}

// =====================================================================
// CUB-backed buildGraphSparsityCub
// =====================================================================
// Same I/O contract as buildGraphSparsity. Internal pipeline:
//   1. Build edge list with the existing kernel.
//   2. Append diagonals (sequence).
//   3. Pack (row, col) → uint64_t key (row in high 32, col in low 32).
//      Invalid entries (row<0 or col<0) packed as MAX so they sort to the end
//      and get clipped before unique.
//   4. cub::DeviceRadixSort::SortKeys over uint64_t (single-pass radix; faster
//      than thrust comparator sort over zip<int,int>).
//   5. cub::DeviceSelect::Unique to dedupe.
//   6. Decode keys back to row[], col[]. Histogram rows via atomicAdd.
//   7. cub::DeviceScan::ExclusiveSum for rowPtr.
//   8. Diagonal lookup: same as thrust path.
//
// Expected speedup at 217M nonzeros (cube256/16 L1 case): the sort step
// drops from ~150ms (thrust) to ~30-50ms (CUB radix). End-to-end win
// roughly 2-3x on this phase.
template<typename KeyType>
int CvfemSparsityBuilder<KeyType>::buildGraphSparsityCub(
    const KeyType* d_conn0,
    const KeyType* d_conn1,
    const KeyType* d_conn2,
    const KeyType* d_conn3,
    const KeyType* d_conn4,
    const KeyType* d_conn5,
    const KeyType* d_conn6,
    const KeyType* d_conn7,
    size_t numElements,
    const int* d_nodeToDof,
    int numDofs,
    int* d_rowPtr,
    int* d_colInd,
    int* d_diagPtr,
    cudaStream_t stream)
{
    using PackedKey = unsigned long long;
    constexpr PackedKey INVALID_PACKED = ~PackedKey(0);

    // Step 1: edge list as before (12 SCS × 2 directions = 24 edges/element)
    size_t numEdges = numElements * 12 * 2;
    thrust::device_vector<int> d_edgeRow(numEdges);
    thrust::device_vector<int> d_edgeCol(numEdges);

    int blockSize = 256;
    int numBlocks = (numElements + blockSize - 1) / blockSize;
    buildSparsityEdgeListKernel<<<numBlocks, blockSize, 0, stream>>>(
        d_conn0, d_conn1, d_conn2, d_conn3,
        d_conn4, d_conn5, d_conn6, d_conn7,
        d_nodeToDof, numElements,
        thrust::raw_pointer_cast(d_edgeRow.data()),
        thrust::raw_pointer_cast(d_edgeCol.data()));

    // Step 2-3: pack edges + diagonals into uint64_t keys.
    size_t totalEntries = numEdges + numDofs;
    thrust::device_vector<PackedKey> d_keysIn(totalEntries);

    // Pack edges. Threads with row<0 || col<0 emit INVALID_PACKED.
    {
        int nB = (numEdges + blockSize - 1) / blockSize;
        const int* rowPtr_ = thrust::raw_pointer_cast(d_edgeRow.data());
        const int* colPtr_ = thrust::raw_pointer_cast(d_edgeCol.data());
        PackedKey* outPtr  = thrust::raw_pointer_cast(d_keysIn.data());
        thrust::for_each(mars::gpuPar.on(stream),
            thrust::counting_iterator<size_t>(0),
            thrust::counting_iterator<size_t>(numEdges),
            [rowPtr_, colPtr_, outPtr] __device__ (size_t i) {
                int r = rowPtr_[i];
                int c = colPtr_[i];
                if (r < 0 || c < 0) {
                    outPtr[i] = INVALID_PACKED;
                } else {
                    outPtr[i] = (static_cast<PackedKey>(static_cast<unsigned int>(r)) << 32)
                              |  static_cast<PackedKey>(static_cast<unsigned int>(c));
                }
            });
    }
    // Pack diagonals starting at offset numEdges. Diagonal (i,i) for i in [0, numDofs).
    {
        PackedKey* outPtr = thrust::raw_pointer_cast(d_keysIn.data()) + numEdges;
        thrust::for_each(mars::gpuPar.on(stream),
            thrust::counting_iterator<int>(0),
            thrust::counting_iterator<int>(numDofs),
            [outPtr] __device__ (int i) {
                outPtr[i] = (static_cast<PackedKey>(static_cast<unsigned int>(i)) << 32)
                          |  static_cast<PackedKey>(static_cast<unsigned int>(i));
            });
    }

    // Free the int arrays now; CUB sort is on packed keys only.
    d_edgeRow.clear(); d_edgeRow.shrink_to_fit();
    d_edgeCol.clear(); d_edgeCol.shrink_to_fit();

    // Step 4: CUB radix sort.
    thrust::device_vector<PackedKey> d_keysOut(totalEntries);
    {
        size_t tempBytes = 0;
        cub::DeviceRadixSort::SortKeys(
            nullptr, tempBytes,
            thrust::raw_pointer_cast(d_keysIn.data()),
            thrust::raw_pointer_cast(d_keysOut.data()),
            int(totalEntries), 0, sizeof(PackedKey) * 8, stream);
        thrust::device_vector<unsigned char> d_temp(tempBytes);
        cub::DeviceRadixSort::SortKeys(
            thrust::raw_pointer_cast(d_temp.data()), tempBytes,
            thrust::raw_pointer_cast(d_keysIn.data()),
            thrust::raw_pointer_cast(d_keysOut.data()),
            int(totalEntries), 0, sizeof(PackedKey) * 8, stream);
    }

    // Free the input buffer; we keep d_keysOut.
    d_keysIn.clear(); d_keysIn.shrink_to_fit();

    // Step 5: CUB unique. Output count via DeviceSelect::Unique.
    thrust::device_vector<PackedKey> d_keysUniq(totalEntries);
    int  h_uniqCount = 0;
    {
        thrust::device_vector<int> d_uniqCount(1);
        size_t tempBytes = 0;
        cub::DeviceSelect::Unique(
            nullptr, tempBytes,
            thrust::raw_pointer_cast(d_keysOut.data()),
            thrust::raw_pointer_cast(d_keysUniq.data()),
            thrust::raw_pointer_cast(d_uniqCount.data()),
            int(totalEntries), stream);
        thrust::device_vector<unsigned char> d_temp(tempBytes);
        cub::DeviceSelect::Unique(
            thrust::raw_pointer_cast(d_temp.data()), tempBytes,
            thrust::raw_pointer_cast(d_keysOut.data()),
            thrust::raw_pointer_cast(d_keysUniq.data()),
            thrust::raw_pointer_cast(d_uniqCount.data()),
            int(totalEntries), stream);
        cudaMemcpyAsync(&h_uniqCount, thrust::raw_pointer_cast(d_uniqCount.data()),
                        sizeof(int), cudaMemcpyDeviceToHost, stream);
        cudaStreamSynchronize(stream);
    }

    // Strip trailing INVALID_PACKED entries (sort puts them at the end).
    // Binary-search for the first INVALID. Cheap one-shot device call.
    int nnz = h_uniqCount;
    {
        // Pull the last entry; if it's INVALID, scan back. In practice INVALID
        // is a contiguous tail block; one binary search on host suffices via a
        // single d2h of the last few entries. Simplest: pull last entry, if
        // INVALID, do a host-side binary search via a small d2h.
        if (h_uniqCount > 0) {
            PackedKey lastKey = 0;
            cudaMemcpyAsync(&lastKey,
                thrust::raw_pointer_cast(d_keysUniq.data()) + h_uniqCount - 1,
                sizeof(PackedKey), cudaMemcpyDeviceToHost, stream);
            cudaStreamSynchronize(stream);
            if (lastKey == INVALID_PACKED) {
                // Linear scan from the end (worst case ~few k entries are INVALID).
                // Using thrust::lower_bound to keep all on device:
                auto it = thrust::lower_bound(
                    mars::gpuPar.on(stream),
                    d_keysUniq.begin(), d_keysUniq.begin() + h_uniqCount,
                    INVALID_PACKED);
                nnz = int(it - d_keysUniq.begin());
            }
        }
    }
    d_keysOut.clear(); d_keysOut.shrink_to_fit();

    // Step 6: decode keys back → row[], col[]. Histogram rows.
    thrust::device_vector<int> d_rowCounts(numDofs, 0);
    thrust::device_vector<int> d_decodedCol(nnz);
    {
        const PackedKey* keysPtr = thrust::raw_pointer_cast(d_keysUniq.data());
        int* colOutPtr = thrust::raw_pointer_cast(d_decodedCol.data());
        int* rowCntPtr = thrust::raw_pointer_cast(d_rowCounts.data());
        thrust::for_each(mars::gpuPar.on(stream),
            thrust::counting_iterator<int>(0),
            thrust::counting_iterator<int>(nnz),
            [keysPtr, colOutPtr, rowCntPtr] __device__ (int i) {
                PackedKey k = keysPtr[i];
                int row = static_cast<int>(static_cast<unsigned int>(k >> 32));
                int col = static_cast<int>(static_cast<unsigned int>(k & 0xFFFFFFFFull));
                colOutPtr[i] = col;
                atomicAdd(&rowCntPtr[row], 1);
            });
    }

    // Step 7: rowPtr via cub::DeviceScan::ExclusiveSum.
    {
        size_t tempBytes = 0;
        cub::DeviceScan::ExclusiveSum(
            nullptr, tempBytes,
            thrust::raw_pointer_cast(d_rowCounts.data()),
            d_rowPtr,
            numDofs + 1, stream);
        thrust::device_vector<unsigned char> d_temp(tempBytes);
        cub::DeviceScan::ExclusiveSum(
            thrust::raw_pointer_cast(d_temp.data()), tempBytes,
            thrust::raw_pointer_cast(d_rowCounts.data()),
            d_rowPtr,
            numDofs + 1, stream);
        // CUB ExclusiveSum writes numDofs+1 entries reading numDofs+1 inputs.
        // Last input is undefined (we wrote only numDofs counts); the scan's
        // last output equals sum of first numDofs counts = nnz. To be safe,
        // explicitly write rowPtr[numDofs] = nnz.
        cudaMemcpyAsync(d_rowPtr + numDofs, &nnz, sizeof(int),
                        cudaMemcpyHostToDevice, stream);
    }

    // Copy decoded col indices to caller's d_colInd (if requested).
    if (d_colInd != nullptr) {
        cudaMemcpyAsync(d_colInd,
                        thrust::raw_pointer_cast(d_decodedCol.data()),
                        nnz * sizeof(int),
                        cudaMemcpyDeviceToDevice, stream);
    }

    // Diagonal positions: same logic as thrust path.
    if (d_diagPtr != nullptr && d_colInd != nullptr) {
        thrust::for_each(mars::gpuPar.on(stream),
            thrust::make_counting_iterator(0),
            thrust::make_counting_iterator(numDofs),
            [rowPtr = d_rowPtr, colInd = d_colInd, diagPtr = d_diagPtr]
            __device__ (int row) {
                int start = rowPtr[row];
                int end   = rowPtr[row + 1];
                int lo = start, hi = end;
                while (lo < hi) {
                    int mid = (lo + hi) / 2;
                    if (colInd[mid] < row) lo = mid + 1;
                    else                   hi = mid;
                }
                diagPtr[row] = lo;
            });
    }
    cudaStreamSynchronize(stream);
    return nnz;
}

// Full element-local sparsity: emit all 8x8 = 64 (dofI, dofJ) pairs per hex.
template<typename KeyType>
__global__ void buildFullEdgeListKernel(
    const KeyType* __restrict__ conn0,
    const KeyType* __restrict__ conn1,
    const KeyType* __restrict__ conn2,
    const KeyType* __restrict__ conn3,
    const KeyType* __restrict__ conn4,
    const KeyType* __restrict__ conn5,
    const KeyType* __restrict__ conn6,
    const KeyType* __restrict__ conn7,
    const int* __restrict__ nodeToDof,
    size_t numElements,
    int* edgeListRow,
    int* edgeListCol)
{
    size_t e = blockIdx.x * blockDim.x + threadIdx.x;
    if (e >= numElements) return;

    KeyType nodes[8];
    nodes[0] = conn0[e]; nodes[1] = conn1[e]; nodes[2] = conn2[e]; nodes[3] = conn3[e];
    nodes[4] = conn4[e]; nodes[5] = conn5[e]; nodes[6] = conn6[e]; nodes[7] = conn7[e];

    int dofs[8];
    for (int n = 0; n < 8; ++n) dofs[n] = nodeToDof[nodes[n]];

    size_t base = e * 64;
    for (int i = 0; i < 8; ++i)
    {
        for (int j = 0; j < 8; ++j)
        {
            size_t idx = base + i * 8 + j;
            if (dofs[i] >= 0 && dofs[j] >= 0)
            {
                edgeListRow[idx] = dofs[i];
                edgeListCol[idx] = dofs[j];
            }
            else
            {
                edgeListRow[idx] = -1;
                edgeListCol[idx] = -1;
            }
        }
    }
}

template<typename KeyType>
int CvfemSparsityBuilder<KeyType>::buildFullSparsity(
    const KeyType* d_conn0,
    const KeyType* d_conn1,
    const KeyType* d_conn2,
    const KeyType* d_conn3,
    const KeyType* d_conn4,
    const KeyType* d_conn5,
    const KeyType* d_conn6,
    const KeyType* d_conn7,
    size_t numElements,
    const int* d_nodeToDof,
    int numDofs,
    int* d_rowPtr,
    int* d_colInd,
    int* d_diagPtr,
    cudaStream_t stream)
{
    size_t numEdges = numElements * 64;
    thrust::device_vector<int> d_edgeRow(numEdges);
    thrust::device_vector<int> d_edgeCol(numEdges);

    int blockSize = 256;
    int numBlocks = (numElements + blockSize - 1) / blockSize;
    buildFullEdgeListKernel<<<numBlocks, blockSize, 0, stream>>>(
        d_conn0, d_conn1, d_conn2, d_conn3,
        d_conn4, d_conn5, d_conn6, d_conn7,
        d_nodeToDof, numElements,
        thrust::raw_pointer_cast(d_edgeRow.data()),
        thrust::raw_pointer_cast(d_edgeCol.data()));

    auto new_end = thrust::remove_if(
        thrust::device,
        thrust::make_zip_iterator(thrust::make_tuple(d_edgeRow.begin(), d_edgeCol.begin())),
        thrust::make_zip_iterator(thrust::make_tuple(d_edgeRow.end(), d_edgeCol.end())),
        [] __device__(const thrust::tuple<int, int>& t) { return thrust::get<0>(t) < 0; });

    size_t validEntries = thrust::distance(
        thrust::make_zip_iterator(thrust::make_tuple(d_edgeRow.begin(), d_edgeCol.begin())), new_end);
    d_edgeRow.resize(validEntries);
    d_edgeCol.resize(validEntries);

    thrust::sort(
        thrust::device,
        thrust::make_zip_iterator(thrust::make_tuple(d_edgeRow.begin(), d_edgeCol.begin())),
        thrust::make_zip_iterator(thrust::make_tuple(d_edgeRow.end(), d_edgeCol.end())));

    auto unique_end = thrust::unique(
        thrust::device,
        thrust::make_zip_iterator(thrust::make_tuple(d_edgeRow.begin(), d_edgeCol.begin())),
        thrust::make_zip_iterator(thrust::make_tuple(d_edgeRow.end(), d_edgeCol.end())));

    int nnz = thrust::distance(
        thrust::make_zip_iterator(thrust::make_tuple(d_edgeRow.begin(), d_edgeCol.begin())), unique_end);
    d_edgeRow.resize(nnz);
    d_edgeCol.resize(nnz);

    thrust::device_vector<int> d_rowCounts(numDofs, 0);
    thrust::for_each(
        thrust::device, d_edgeRow.begin(), d_edgeRow.end(),
        [counts = thrust::raw_pointer_cast(d_rowCounts.data())] __device__(int row) { atomicAdd(&counts[row], 1); });

    thrust::device_vector<int> d_rowPtrTemp(numDofs + 1);
    thrust::exclusive_scan(thrust::device, d_rowCounts.begin(), d_rowCounts.end(), d_rowPtrTemp.begin());
    int lastCount, lastPtr;
    cudaMemcpy(&lastCount, thrust::raw_pointer_cast(d_rowCounts.data() + numDofs - 1), sizeof(int), cudaMemcpyDeviceToHost);
    cudaMemcpy(&lastPtr, thrust::raw_pointer_cast(d_rowPtrTemp.data() + numDofs - 1), sizeof(int), cudaMemcpyDeviceToHost);
    int finalVal = lastPtr + lastCount;
    cudaMemcpy(thrust::raw_pointer_cast(d_rowPtrTemp.data() + numDofs), &finalVal, sizeof(int), cudaMemcpyHostToDevice);

    cudaMemcpy(d_rowPtr, thrust::raw_pointer_cast(d_rowPtrTemp.data()), (numDofs + 1) * sizeof(int),
                cudaMemcpyDeviceToDevice);

    if (d_colInd != nullptr)
    {
        cudaMemcpy(d_colInd, thrust::raw_pointer_cast(d_edgeCol.data()), nnz * sizeof(int), cudaMemcpyDeviceToDevice);
    }

    if (d_diagPtr != nullptr && d_colInd != nullptr)
    {
        thrust::for_each(
            thrust::device, thrust::make_counting_iterator(0), thrust::make_counting_iterator(numDofs),
            [rowPtr = d_rowPtr, colInd = d_colInd, diagPtr = d_diagPtr] __device__(int row)
            {
                int start = rowPtr[row];
                int end   = rowPtr[row + 1];
                int lo = start, hi = end;
                while (lo < hi)
                {
                    int mid = lo + (hi - lo) / 2;
                    if (colInd[mid] < row) lo = mid + 1;
                    else hi = mid;
                }
                diagPtr[row] = lo;
            });
    }

    return nnz;
}

// Count and fill use the same support. One regular interior node contributes
// 7 x 7 candidate pairs, even though its eight hexes touch 24 surfaces.
template<bool Count, class KeyType>
__global__ void buildDDTEdgeListKernel(HexDdtStencil<KeyType> stencil, size_t nodes,
                                       unsigned long long* offsets, int* rows, int* cols)
{
    size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= nodes) return;
    int ids[hexDdtMaxFaces + 1];
    int n = stencil.support(i, d_hexLRSCV, ids);
    if constexpr (Count)
    {
        if (n < 0) atomicExch(offsets + nodes + 1, 1ULL);
        offsets[i + 1] = n < 0 ? 0 : n * n;
    }
    else
    {
        size_t pos = offsets[i];
        for (int r = 0; r < n; ++r)
            for (int c = 0; c < n; ++c)
            {
                rows[pos] = ids[r];
                cols[pos++] = ids[c];
            }
    }
}

// The column allocator can be a local lambda. NVCC then rejects extended
// device lambdas inside buildHexDDTSparsity, so use named functors here.
struct CountHexDdtRow
{
    int* offsets;

    __device__ void operator()(int row) const { atomicAdd(offsets + row + 1, 1); }
};

struct FindHexDdtDiagonal
{
    const int* rows;
    const int* cols;
    int* diagonal;

    __device__ void operator()(int i) const
    {
        if (rows[i] == cols[i]) diagonal[rows[i]] = i;
    }
};

// The stepper can allocate its column array once the unique count is
// known, without repeating the entire sort. The raw-pointer API below
// also supports callers that query the size before supplying storage.
template<class KeyType, class AllocateColumns>
int buildHexDDTSparsity(HexDdtStencil<KeyType> stencil, size_t nodes, int dofs, int* rowPtr,
                        AllocateColumns allocateColumns, int* diagPtr, cudaStream_t stream)
{
    auto policy = mars::gpuPar.on(stream);
    constexpr int block = 256;
    int grid = int((nodes + block - 1) / block);
    thrust::device_vector<unsigned long long> offsets(nodes + 2, 0);
    auto* off = thrust::raw_pointer_cast(offsets.data());
    if (nodes)
    {
        buildDDTEdgeListKernel<true><<<grid, block, 0, stream>>>(stencil, nodes, off, nullptr, nullptr);
        if (cudaGetLastError() != cudaSuccess) return -3;
        thrust::inclusive_scan(policy, offsets.begin() + 1, offsets.begin() + nodes + 1, offsets.begin() + 1);
    }
    // Return only the allocation size and the overflow flag, together.
    unsigned long long totals[2];
    if (cudaMemcpyAsync(totals, off + nodes, sizeof(totals), cudaMemcpyDeviceToHost, stream) != cudaSuccess ||
        cudaStreamSynchronize(stream) != cudaSuccess) return -3;
    if (totals[1]) return -1;
    size_t pairs = totals[0];
    thrust::fill_n(policy, rowPtr, size_t(dofs) + 1, 0);
    if (!pairs)
    {
        allocateColumns(0);
        if (diagPtr) thrust::fill_n(policy, diagPtr, dofs, -1);
        return 0;
    }

    thrust::device_vector<int> rows(pairs), cols(pairs);
    buildDDTEdgeListKernel<false><<<grid, block, 0, stream>>>(
        stencil, nodes, off, thrust::raw_pointer_cast(rows.data()), thrust::raw_pointer_cast(cols.data()));
    if (cudaGetLastError() != cudaSuccess) return -3;
    auto first = thrust::make_zip_iterator(thrust::make_tuple(rows.begin(), cols.begin()));
    auto last = thrust::make_zip_iterator(thrust::make_tuple(rows.end(), cols.end()));
    thrust::sort(policy, first, last);
    auto count = thrust::unique(policy, first, last) - first;
    if (count > std::numeric_limits<int>::max()) return -2;
    int nnz = int(count);

    thrust::for_each(policy, rows.begin(), rows.begin() + nnz, CountHexDdtRow{rowPtr});
    thrust::inclusive_scan(policy, rowPtr, rowPtr + size_t(dofs) + 1, rowPtr);
    int* colInd = allocateColumns(nnz);
    if (colInd)
    {
        if (cudaMemcpyAsync(colInd, thrust::raw_pointer_cast(cols.data()), size_t(nnz) * sizeof(int),
                            cudaMemcpyDeviceToDevice, stream) != cudaSuccess) return -3;
        if (diagPtr)
        {
            thrust::fill_n(policy, diagPtr, dofs, -1);
            const int* row = thrust::raw_pointer_cast(rows.data());
            thrust::for_each(policy, thrust::make_counting_iterator(0), thrust::make_counting_iterator(nnz),
                FindHexDdtDiagonal{row, colInd, diagPtr});
        }
    }
    return cudaStreamSynchronize(stream) == cudaSuccess ? nnz : -3;
}

template<typename KeyType>
int CvfemSparsityBuilder<KeyType>::buildDDTSparsity(
    const KeyType* d_conn0,
    const KeyType* d_conn1,
    const KeyType* d_conn2,
    const KeyType* d_conn3,
    const KeyType* d_conn4,
    const KeyType* d_conn5,
    const KeyType* d_conn6,
    const KeyType* d_conn7,
    size_t numElements,
    size_t numNodes,
    const KeyType* d_nodeToElemOffsets,
    const KeyType* d_nodeToElemList,
    const int* d_nodeToDof,
    int numDofs,
    int* d_rowPtr,
    int* d_colInd,
    int* d_diagPtr,
    cudaStream_t stream)
{
    (void)numElements;
    HexDdtStencil<KeyType> stencil{{d_conn0, d_conn1, d_conn2, d_conn3, d_conn4, d_conn5, d_conn6, d_conn7},
                                  d_nodeToElemOffsets, d_nodeToElemList, d_nodeToDof};
    return buildHexDDTSparsity(stencil, numNodes, numDofs, d_rowPtr,
                               [d_colInd](int) { return d_colInd; }, d_diagPtr, stream);
}

// The distinct neighbour DOFs of node i (its 1-ring through the SCS edges), in
// the order the elements and their faces list them; at most maxOthers, hitCap
// set when there were more. Shared by the dense and the exact-size kernels below
// so the two emit the same pairs.
template<typename KeyType>
__device__ inline int tetDDTNeighbours(
    size_t i,
    const KeyType* __restrict__ conn0,
    const KeyType* __restrict__ conn1,
    const KeyType* __restrict__ conn2,
    const KeyType* __restrict__ conn3,
    const KeyType* __restrict__ nodeToElemOffsets,
    const KeyType* __restrict__ nodeToElemList,
    const int* __restrict__ nodeToDof,
    int maxOthers,
    int* otherDofs,
    bool& hitCap)
{
    // Local copy of the Tet4 SCS L/R pairs (same as d_tetLRSCV in
    // mars_element_traits.hpp); kept local so this header does not depend on it.
    const int lr_pairs[12] = {0,1, 1,2, 0,2, 0,3, 1,3, 2,3};
    constexpr int nodeFaces[4][3] = { {0,2,3}, {0,1,4}, {1,2,5}, {3,4,5} };
    int otherCount = 0;
    hitCap = false;

    KeyType eStart = nodeToElemOffsets[i];
    KeyType eEnd   = nodeToElemOffsets[i + 1];
    for (KeyType ep = eStart; ep < eEnd; ++ep)
    {
        KeyType e = nodeToElemList[ep];
        KeyType en[4] = {conn0[e], conn1[e], conn2[e], conn3[e]};
        int iLocal = -1;
        for (int k = 0; k < 4; ++k) if (en[k] == (KeyType)i) iLocal = k;
        if (iLocal < 0) continue;

        for (int gi = 0; gi < 3; ++gi)
        {
            int gFace = nodeFaces[iLocal][gi];
            int gL_local = lr_pairs[gFace * 2];
            int gR_local = lr_pairs[gFace * 2 + 1];
            int otherLocal = (iLocal == gL_local) ? gR_local : gL_local;
            KeyType otherNode = en[otherLocal];
            int otherDof = nodeToDof[otherNode];
            if (otherDof < 0) continue;
            bool seen = false;
            for (int s = 0; s < otherCount; ++s)
                if (otherDofs[s] == otherDof) { seen = true; break; }
            if (seen) continue;
            if (otherCount >= maxOthers) { hitCap = true; continue; } // count, do not silently break
            otherDofs[otherCount++] = otherDof;
        }
    }
    return otherCount;
}

// Node i's pairs: (i,i), (i,o), (o,i) and every (o,p) for o, p in its 1-ring,
// (otherCount + 1)^2 of them, written from edgeListRow/Col[base].
__device__ inline void tetDDTEmitPairs(int dofI, const int* otherDofs, int otherCount, size_t base,
                                       int* edgeListRow, int* edgeListCol)
{
    size_t slot = base;
    edgeListRow[slot] = dofI; edgeListCol[slot] = dofI; ++slot;
    for (int s = 0; s < otherCount; ++s)
    {
        edgeListRow[slot] = dofI;         edgeListCol[slot] = otherDofs[s]; ++slot;
        edgeListRow[slot] = otherDofs[s]; edgeListCol[slot] = dofI;         ++slot;
    }
    for (int s = 0; s < otherCount; ++s)
        for (int t = 0; t < otherCount; ++t)
        {
            edgeListRow[slot] = otherDofs[s]; edgeListCol[slot] = otherDofs[t]; ++slot;
        }
}

// Tet4 DDT sparsity edge-list kernel, DENSE scratch (MARS_DDT_TET_DENSE=1, the
// layout before 2026-11-29): (cap+1)^2 slots per node, -1 where unused. Same
// node-driven two-hop emission as buildDDTEdgeListKernel, but tet has 4 corners
// and 6 SCS edges, so the per-corner incidence is nodeFacesTet[4][3]:
//   face: 0(0,1) 1(1,2) 2(0,2) 3(0,3) 4(1,3) 5(2,3)
//   node0 -> faces {0,2,3}, node1 -> {0,1,4}, node2 -> {1,2,5}, node3 -> {3,4,5}
// This MUST stay in lock-step with the assembleDDTPerNodeKernelTet enumeration
// in the pump solver, or the assembler will write columns the pattern lacks.
template<typename KeyType>
__global__ void buildDDTEdgeListKernelTet(
    const KeyType* __restrict__ conn0,
    const KeyType* __restrict__ conn1,
    const KeyType* __restrict__ conn2,
    const KeyType* __restrict__ conn3,
    const KeyType* __restrict__ nodeToElemOffsets,
    const KeyType* __restrict__ nodeToElemList,
    const int* __restrict__ nodeToDof,
    size_t numNodes,
    int maxEdgesPerNode,
    int* edgeListRow,
    int* edgeListCol,
    int* overflowCount,   // [0]=#nodes that hit the neighbour cap, [1]=max valence seen
    int maxOthers)
{
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= numNodes) return;

    int dofI = nodeToDof[i];
    size_t base = i * size_t(maxEdgesPerNode);

    for (int s = 0; s < maxEdgesPerNode; ++s)
    {
        edgeListRow[base + s] = -1;
        edgeListCol[base + s] = -1;
    }

    if (dofI < 0) return; // orphan/ghost-only node with no owned DOF

    // Distinct neighbour DOFs (the node's 1-ring). REAL unstructured tet
    // interior nodes reach valence 40-70+; the cap below MUST equal kMaxOthers
    // in buildDDTSparsityTet so the (cap+1)^2 slot budget matches. Overflow is
    // counted (not silent) and reported by the caller.
    constexpr int MAX_OTHERS = MARS_DDT_TET_MAX_OTHERS;
    int otherDofs[MAX_OTHERS];
    bool hitCap = false;
    int otherCount = tetDDTNeighbours(i, conn0, conn1, conn2, conn3, nodeToElemOffsets, nodeToElemList,
                                      nodeToDof, maxOthers, otherDofs, hitCap);
    if (hitCap) atomicAdd(&overflowCount[0], 1);
    atomicMax(&overflowCount[1], otherCount);
    tetDDTEmitPairs(dofI, otherDofs, otherCount, base, edgeListRow, edgeListCol);
}

// Exact-size scratch, pass 1: node i's pair count, (otherCount + 1)^2 (0 for a
// node without a DOF), and the neighbour-cap statistics.
template<typename KeyType>
__global__ void countDDTPairsKernelTet(
    const KeyType* __restrict__ conn0,
    const KeyType* __restrict__ conn1,
    const KeyType* __restrict__ conn2,
    const KeyType* __restrict__ conn3,
    const KeyType* __restrict__ nodeToElemOffsets,
    const KeyType* __restrict__ nodeToElemList,
    const int* __restrict__ nodeToDof,
    size_t numNodes,
    size_t* pairCount,
    int* overflowCount,
    int maxOthers)
{
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= numNodes) return;
    pairCount[i] = 0;
    if (nodeToDof[i] < 0) return;
    int otherDofs[MARS_DDT_TET_MAX_OTHERS];
    bool hitCap = false;
    int otherCount = tetDDTNeighbours(i, conn0, conn1, conn2, conn3, nodeToElemOffsets, nodeToElemList,
                                      nodeToDof, maxOthers, otherDofs, hitCap);
    if (hitCap) atomicAdd(&overflowCount[0], 1);
    atomicMax(&overflowCount[1], otherCount);
    pairCount[i] = size_t(otherCount + 1) * size_t(otherCount + 1);
}

// Exact-size scratch, pass 2: node i's pairs from pairOffset[i] (the exclusive
// scan of pass 1), in the dense kernel's order.
template<typename KeyType>
__global__ void emitDDTPairsKernelTet(
    const KeyType* __restrict__ conn0,
    const KeyType* __restrict__ conn1,
    const KeyType* __restrict__ conn2,
    const KeyType* __restrict__ conn3,
    const KeyType* __restrict__ nodeToElemOffsets,
    const KeyType* __restrict__ nodeToElemList,
    const int* __restrict__ nodeToDof,
    size_t numNodes,
    const size_t* __restrict__ pairOffset,
    int* edgeListRow,
    int* edgeListCol,
    int maxOthers)
{
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= numNodes) return;
    int dofI = nodeToDof[i];
    if (dofI < 0) return;
    int otherDofs[MARS_DDT_TET_MAX_OTHERS];
    bool hitCap = false;
    int otherCount = tetDDTNeighbours(i, conn0, conn1, conn2, conn3, nodeToElemOffsets, nodeToElemList,
                                      nodeToDof, maxOthers, otherDofs, hitCap);
    tetDDTEmitPairs(dofI, otherDofs, otherCount, pairOffset[i], edgeListRow, edgeListCol);
}

// Setup memory probe (MARS_SETUP_MEM=1): the GPU memory in use, the maximum over
// the ranks, printed on rank 0 with the label. Collective when MPI is up: every
// rank must call it at the same point.
inline void setupMemProbe(const std::string& label, double extraGiB = -1.0)
{
    if (std::getenv("MARS_SETUP_MEM") == nullptr) return;
    cudaCheckCall(cudaDeviceSynchronize());
    size_t freeB = 0, totalB = 0;
    cudaCheckCall(cudaMemGetInfo(&freeB, &totalB));
    double used = double(totalB - freeB) / double(1ull << 30), maxUsed = used, maxExtra = extraGiB;
    int rank = 0;
#ifdef MARS_ENABLE_MPI
    int mpiInit = 0;
    MPI_Initialized(&mpiInit);
    if (mpiInit)
    {
        MPI_Allreduce(&used, &maxUsed, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
        MPI_Allreduce(&extraGiB, &maxExtra, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
        MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    }
#endif
    if (rank == 0)
    {
        std::cout << "  [setup-mem] " << std::left << std::setw(52) << label << std::right << std::fixed
                  << std::setprecision(2) << std::setw(8) << maxUsed << " GiB in use (max over ranks, of "
                  << double(totalB) / double(1ull << 30) << ")";
        if (maxExtra >= 0) std::cout << ", " << maxExtra << " GiB transient";
        std::cout << "\n" << std::defaultfloat << std::flush;
    }
}

template<typename KeyType>
int CvfemSparsityBuilder<KeyType>::buildDDTSparsityTet(
    const KeyType* d_conn0,
    const KeyType* d_conn1,
    const KeyType* d_conn2,
    const KeyType* d_conn3,
    size_t numElements,
    size_t numNodes,
    const KeyType* d_nodeToElemOffsets,
    const KeyType* d_nodeToElemList,
    const int* d_nodeToDof,
    int numDofs,
    int* d_rowPtr,
    int* d_colInd,
    int* d_diagPtr,
    cudaStream_t stream)
{
    auto policy = mars::gpuPar.on(stream);
    (void)numElements; // not needed -- node->element CSR encodes it
    // Distinct-neighbour cap for the 1-ring, shared by the kernels via the macro.
    // Real tet valence can hit 40-70+; see the macro comment.
    constexpr int kMaxOthers       = MARS_DDT_TET_MAX_OTHERS;
    constexpr int kMaxEdgesPerNode = (kMaxOthers + 1) * (kMaxOthers + 1);

    // The candidate pairs, deduped by the sort+unique below. Since 2026-11-29
    // the scratch is sized exactly: a counting pass, a scan, then the pairs,
    // sum_i (k_i+1)^2 of them (k_i the node's realized 1-ring valence, typically
    // 13-30) instead of (cap+1)^2 = 9409 per node, the 75 KB per local node that
    // ran large graded meshes out of GPU memory. The same pairs in the same
    // order, so the CSR is bitwise the same. MARS_DDT_TET_DENSE=1 restores the
    // dense scratch (for comparison).
    const bool dense = std::getenv("MARS_DDT_TET_DENSE") != nullptr;

    // Overflow counter: [0]=#nodes whose realized 1-ring hit the cap (columns
    // dropped -> incomplete A_fem rows), [1]=max realized valence seen. Reported
    // on rank 0 so a too-small cap is never silent again.
    thrust::device_vector<int> d_overflow(2, 0);

    int blockSize = 256;
    int numBlocks = (numNodes + blockSize - 1) / blockSize;
    thrust::device_vector<int> d_edgeRow;
    thrust::device_vector<int> d_edgeCol;
    setupMemProbe(dense ? "tet DDT sparsity: before the dense scratch" : "tet DDT sparsity: before the exact scratch");
    if (dense)
    {
        size_t numEdges = numNodes * size_t(kMaxEdgesPerNode);
        d_edgeRow.resize(numEdges);
        d_edgeCol.resize(numEdges);
        if (numNodes > 0)
            buildDDTEdgeListKernelTet<<<numBlocks, blockSize, 0, stream>>>(
                d_conn0, d_conn1, d_conn2, d_conn3,
                d_nodeToElemOffsets, d_nodeToElemList,
                d_nodeToDof, numNodes, kMaxEdgesPerNode,
                thrust::raw_pointer_cast(d_edgeRow.data()),
                thrust::raw_pointer_cast(d_edgeCol.data()),
                thrust::raw_pointer_cast(d_overflow.data()),
                kMaxOthers);
    }
    else
    {
        thrust::device_vector<size_t> d_pairOffset(numNodes + 1, 0);
        if (numNodes > 0)
            countDDTPairsKernelTet<<<numBlocks, blockSize, 0, stream>>>(
                d_conn0, d_conn1, d_conn2, d_conn3,
                d_nodeToElemOffsets, d_nodeToElemList, d_nodeToDof, numNodes,
                thrust::raw_pointer_cast(d_pairOffset.data()),
                thrust::raw_pointer_cast(d_overflow.data()), kMaxOthers);
        cudaCheckError();
        thrust::exclusive_scan(policy, d_pairOffset.begin(), d_pairOffset.end(), d_pairOffset.begin());
        size_t numEdges = 0;
        cudaCheckCall(cudaMemcpyAsync(&numEdges, thrust::raw_pointer_cast(d_pairOffset.data()) + numNodes,
                                      sizeof(numEdges), cudaMemcpyDeviceToHost, stream));
        cudaCheckCall(cudaStreamSynchronize(stream));
        d_edgeRow.resize(numEdges);
        d_edgeCol.resize(numEdges);
        if (numNodes > 0)
            emitDDTPairsKernelTet<<<numBlocks, blockSize, 0, stream>>>(
                d_conn0, d_conn1, d_conn2, d_conn3,
                d_nodeToElemOffsets, d_nodeToElemList, d_nodeToDof, numNodes,
                thrust::raw_pointer_cast(d_pairOffset.data()),
                thrust::raw_pointer_cast(d_edgeRow.data()),
                thrust::raw_pointer_cast(d_edgeCol.data()), kMaxOthers);
    }
    cudaCheckError();
    setupMemProbe(dense ? "tet DDT sparsity: dense scratch filled" : "tet DDT sparsity: exact scratch filled",
                  double(d_edgeRow.size()) * 2 * sizeof(int) / double(1ull << 30));

    // Read + report overflow. Only the colInd pass (d_colInd != nullptr) prints,
    // so the two-call rowPtr-then-colInd setup logs once. The rank guard uses
    // MPI if available; fall back to printing unconditionally otherwise.
    if (d_colInd != nullptr)
    {
        int h_overflow[2] = {0, 0};
        cudaCheckCall(cudaMemcpyAsync(h_overflow, thrust::raw_pointer_cast(d_overflow.data()),
                                      sizeof(h_overflow), cudaMemcpyDeviceToHost, stream));
        cudaCheckCall(cudaStreamSynchronize(stream));
        int rank = 0;
#ifdef MARS_ENABLE_MPI
        int mpiInit = 0;
        MPI_Initialized(&mpiInit);
        if (mpiInit) MPI_Comm_rank(MPI_COMM_WORLD, &rank);
#endif
        if (rank == 0)
        {
            if (h_overflow[0] > 0)
                std::cout << "  [FemGram-assembly] " << h_overflow[0]
                          << " nodes exceeded the " << kMaxOthers
                          << "-neighbour cap (max valence seen=" << h_overflow[1]
                          << ") -- A_fem rows incomplete, raise MARS_DDT_TET_MAX_OTHERS\n";
            else
                std::cout << "  [FemGram-assembly] 0 nodes exceeded the "
                          << kMaxOthers << "-neighbour cap (max valence seen="
                          << h_overflow[1] << ") -- A_fem sparsity complete\n";
        }
    }

    if (dense)
    {
        auto new_end = thrust::remove_if(
            policy,
            thrust::make_zip_iterator(thrust::make_tuple(d_edgeRow.begin(), d_edgeCol.begin())),
            thrust::make_zip_iterator(thrust::make_tuple(d_edgeRow.end(), d_edgeCol.end())),
            [] __device__(const thrust::tuple<int, int>& t) { return thrust::get<0>(t) < 0; });

        size_t validEntries = thrust::distance(
            thrust::make_zip_iterator(thrust::make_tuple(d_edgeRow.begin(), d_edgeCol.begin())), new_end);
        d_edgeRow.resize(validEntries);
        d_edgeCol.resize(validEntries);
    }

    thrust::sort(
        policy,
        thrust::make_zip_iterator(thrust::make_tuple(d_edgeRow.begin(), d_edgeCol.begin())),
        thrust::make_zip_iterator(thrust::make_tuple(d_edgeRow.end(), d_edgeCol.end())));

    auto unique_end = thrust::unique(
        policy,
        thrust::make_zip_iterator(thrust::make_tuple(d_edgeRow.begin(), d_edgeCol.begin())),
        thrust::make_zip_iterator(thrust::make_tuple(d_edgeRow.end(), d_edgeCol.end())));

    int nnz = thrust::distance(
        thrust::make_zip_iterator(thrust::make_tuple(d_edgeRow.begin(), d_edgeCol.begin())), unique_end);
    d_edgeRow.resize(nnz);
    d_edgeCol.resize(nnz);
    setupMemProbe("tet DDT sparsity: sorted and deduped");

    // The extra zero makes the last offset equal to nnz, even on an empty rank.
    thrust::fill_n(policy, d_rowPtr, size_t(numDofs) + 1, 0);
    thrust::for_each(policy, d_edgeRow.begin(), d_edgeRow.end(),
                     [d_rowPtr] __device__(int row) { atomicAdd(d_rowPtr + row, 1); });
    thrust::exclusive_scan(policy, d_rowPtr, d_rowPtr + size_t(numDofs) + 1, d_rowPtr);

    const int* columns = thrust::raw_pointer_cast(d_edgeCol.data());
    if (d_colInd && nnz > 0)
        cudaCheckCall(cudaMemcpyAsync(d_colInd, columns, size_t(nnz) * sizeof(int), cudaMemcpyDeviceToDevice, stream));

    // Check the sorted pairs on both passes. A rank with zero columns can
    // have a null output pointer but must still join the reduction.
    if (std::getenv("MARS_SETUP_MEM") != nullptr)
    {
        unsigned long long sums[3] = {(unsigned long long)nnz, 0ull, 0ull};
        sums[1] = thrust::transform_reduce(
            policy, thrust::make_counting_iterator<size_t>(0), thrust::make_counting_iterator<size_t>(nnz),
            [colInd = columns] __device__(size_t k) -> unsigned long long { return (unsigned long long)(k + 1) * (unsigned long long)(unsigned)colInd[k]; },
            0ull, thrust::plus<unsigned long long>());
        sums[2] = thrust::transform_reduce(
            policy, thrust::make_counting_iterator<size_t>(0), thrust::make_counting_iterator<size_t>(numDofs),
            [rowPtr = d_rowPtr] __device__(size_t r) -> unsigned long long { return (unsigned long long)(r + 1) * (unsigned long long)(unsigned)rowPtr[r + 1]; },
            0ull, thrust::plus<unsigned long long>());
        unsigned long long total[3] = {sums[0], sums[1], sums[2]};
        int rank = 0;
#ifdef MARS_ENABLE_MPI
        int mpiInit = 0;
        MPI_Initialized(&mpiInit);
        if (mpiInit)
        {
            MPI_Allreduce(sums, total, 3, MPI_UNSIGNED_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
            MPI_Comm_rank(MPI_COMM_WORLD, &rank);
        }
#endif
        if (rank == 0)
            std::cout << "  [tet-DDT-sparsity] " << (dense ? "dense" : "exact") << " scratch: nnz " << total[0]
                      << ", colInd checksum " << total[1] << ", rowPtr checksum " << total[2] << "\n" << std::flush;
    }

    if (d_diagPtr != nullptr && d_colInd != nullptr)
    {
        thrust::for_each(
            policy, thrust::make_counting_iterator(0), thrust::make_counting_iterator(numDofs),
            [rowPtr = d_rowPtr, colInd = d_colInd, diagPtr = d_diagPtr] __device__(int row)
            {
                int start = rowPtr[row];
                int end   = rowPtr[row + 1];
                int lo = start, hi = end;
                while (lo < hi)
                {
                    int mid = lo + (hi - lo) / 2;
                    if (colInd[mid] < row) lo = mid + 1;
                    else hi = mid;
                }
                diagPtr[row] = lo;
            });
    }

    cudaCheckCall(cudaStreamSynchronize(stream));
    return nnz;
}

// ============================================================================
// Tet variant of buildGraphSparsity.
// ============================================================================
// Each tet has 6 SCS edges (one per element edge): (0,1) (1,2) (0,2) (0,3) (1,3) (2,3).
// Each edge contributes 2 directed entries (L->R and R->L) plus the diagonal
// is added after the dedup. Reuses the same thrust dedup pipeline as the hex
// path; the only difference is the edge enumeration in the launch kernel.
template<typename KeyType>
__global__ void buildSparsityEdgeListKernelTet(
    const KeyType* __restrict__ conn0,
    const KeyType* __restrict__ conn1,
    const KeyType* __restrict__ conn2,
    const KeyType* __restrict__ conn3,
    const int* __restrict__ nodeToDof,
    size_t numElements,
    int* edgeListRow,
    int* edgeListCol)
{
    size_t e = blockIdx.x * blockDim.x + threadIdx.x;
    if (e >= numElements) return;

    KeyType nodes[4];
    nodes[0] = conn0[e];
    nodes[1] = conn1[e];
    nodes[2] = conn2[e];
    nodes[3] = conn3[e];

    // Tet4CVFEM SCS pairs (matches mars_cvfem_kernel.hpp Tet4CVFEM::get_scs_nodes).
    const int lr_pairs[12] = {0,1, 1,2, 0,2, 0,3, 1,3, 2,3};

    for (int scs = 0; scs < 6; ++scs) {
        int nodeL = lr_pairs[scs * 2];
        int nodeR = lr_pairs[scs * 2 + 1];

        int dofL = nodeToDof[nodes[nodeL]];
        int dofR = nodeToDof[nodes[nodeR]];

        size_t edgeIdx = e * 6 + scs;

        if (dofL >= 0 && dofR >= 0) {
            edgeListRow[edgeIdx * 2]     = dofL;
            edgeListCol[edgeIdx * 2]     = dofR;
            edgeListRow[edgeIdx * 2 + 1] = dofR;
            edgeListCol[edgeIdx * 2 + 1] = dofL;
        } else {
            edgeListRow[edgeIdx * 2]     = -1;
            edgeListCol[edgeIdx * 2]     = -1;
            edgeListRow[edgeIdx * 2 + 1] = -1;
            edgeListCol[edgeIdx * 2 + 1] = -1;
        }
    }
}

// Tet full element-local edge list: emit all 16 (dofI, dofJ) pairs per tet.
template<typename KeyType>
__global__ void buildFullEdgeListKernelTet(
    const KeyType* __restrict__ conn0,
    const KeyType* __restrict__ conn1,
    const KeyType* __restrict__ conn2,
    const KeyType* __restrict__ conn3,
    const int* __restrict__ nodeToDof,
    size_t numElements,
    int* edgeListRow,
    int* edgeListCol)
{
    size_t e = blockIdx.x * blockDim.x + threadIdx.x;
    if (e >= numElements) return;

    KeyType nodes[4];
    nodes[0] = conn0[e];
    nodes[1] = conn1[e];
    nodes[2] = conn2[e];
    nodes[3] = conn3[e];

    int dofs[4];
    for (int n = 0; n < 4; ++n) dofs[n] = nodeToDof[nodes[n]];

    size_t base = e * 16;
    for (int i = 0; i < 4; ++i)
    {
        for (int j = 0; j < 4; ++j)
        {
            size_t idx = base + i * 4 + j;
            if (dofs[i] >= 0 && dofs[j] >= 0)
            {
                edgeListRow[idx] = dofs[i];
                edgeListCol[idx] = dofs[j];
            }
            else
            {
                edgeListRow[idx] = -1;
                edgeListCol[idx] = -1;
            }
        }
    }
}

template<typename KeyType>
class CvfemTetSparsityBuilder {
public:
    // Build reduced sparsity pattern from tet connectivity.
    // Returns number of non-zeros. Pipeline mirrors CvfemSparsityBuilder::
    // buildGraphSparsity (thrust path); does not yet expose the CUB variant
    // since the perf-critical hex build covers the optimization budget.
    static int buildGraphSparsity(
        const KeyType* d_conn0,
        const KeyType* d_conn1,
        const KeyType* d_conn2,
        const KeyType* d_conn3,
        size_t numElements,
        const int* d_nodeToDof,
        int numDofs,
        int* d_rowPtr,
        int* d_colInd,
        int* d_diagPtr = nullptr,
        cudaStream_t stream = 0)
    {
        size_t numEdges = numElements * 6 * 2;
        thrust::device_vector<int> d_edgeRow(numEdges);
        thrust::device_vector<int> d_edgeCol(numEdges);

        int blockSize = 256;
        int numBlocks = (numElements + blockSize - 1) / blockSize;
        buildSparsityEdgeListKernelTet<<<numBlocks, blockSize, 0, stream>>>(
            d_conn0, d_conn1, d_conn2, d_conn3,
            d_nodeToDof, numElements,
            thrust::raw_pointer_cast(d_edgeRow.data()),
            thrust::raw_pointer_cast(d_edgeCol.data()));

        thrust::device_vector<int> d_diagRow(numDofs);
        thrust::device_vector<int> d_diagCol(numDofs);
        thrust::sequence(thrust::device, d_diagRow.begin(), d_diagRow.end());
        thrust::sequence(thrust::device, d_diagCol.begin(), d_diagCol.end());

        thrust::device_vector<int> d_allRow(numEdges + numDofs);
        thrust::device_vector<int> d_allCol(numEdges + numDofs);
        thrust::copy(thrust::device, d_edgeRow.begin(), d_edgeRow.end(), d_allRow.begin());
        thrust::copy(thrust::device, d_diagRow.begin(), d_diagRow.end(), d_allRow.begin() + numEdges);
        thrust::copy(thrust::device, d_edgeCol.begin(), d_edgeCol.end(), d_allCol.begin());
        thrust::copy(thrust::device, d_diagCol.begin(), d_diagCol.end(), d_allCol.begin() + numEdges);

        auto new_end = thrust::remove_if(
            thrust::device,
            thrust::make_zip_iterator(thrust::make_tuple(d_allRow.begin(), d_allCol.begin())),
            thrust::make_zip_iterator(thrust::make_tuple(d_allRow.end(), d_allCol.end())),
            [] __device__ (const thrust::tuple<int, int>& t) {
                return thrust::get<0>(t) < 0;
            });
        size_t validEntries = thrust::distance(
            thrust::make_zip_iterator(thrust::make_tuple(d_allRow.begin(), d_allCol.begin())),
            new_end);
        d_allRow.resize(validEntries);
        d_allCol.resize(validEntries);

        thrust::sort(thrust::device,
            thrust::make_zip_iterator(thrust::make_tuple(d_allRow.begin(), d_allCol.begin())),
            thrust::make_zip_iterator(thrust::make_tuple(d_allRow.end(),   d_allCol.end())));

        auto unique_end = thrust::unique(thrust::device,
            thrust::make_zip_iterator(thrust::make_tuple(d_allRow.begin(), d_allCol.begin())),
            thrust::make_zip_iterator(thrust::make_tuple(d_allRow.end(),   d_allCol.end())));
        int nnz = thrust::distance(
            thrust::make_zip_iterator(thrust::make_tuple(d_allRow.begin(), d_allCol.begin())),
            unique_end);
        d_allRow.resize(nnz);
        d_allCol.resize(nnz);

        thrust::device_vector<int> d_rowCounts(numDofs, 0);
        thrust::for_each(thrust::device, d_allRow.begin(), d_allRow.end(),
            [counts = thrust::raw_pointer_cast(d_rowCounts.data())] __device__ (int row) {
                atomicAdd(&counts[row], 1);
            });

        thrust::device_vector<int> d_rowPtrTemp(numDofs + 1);
        thrust::exclusive_scan(thrust::device, d_rowCounts.begin(), d_rowCounts.end(), d_rowPtrTemp.begin());
        int lastCount, lastPtr;
        cudaMemcpy(&lastCount, thrust::raw_pointer_cast(d_rowCounts.data() + numDofs - 1), sizeof(int), cudaMemcpyDeviceToHost);
        cudaMemcpy(&lastPtr,   thrust::raw_pointer_cast(d_rowPtrTemp.data() + numDofs - 1), sizeof(int), cudaMemcpyDeviceToHost);
        int finalVal = lastPtr + lastCount;
        cudaMemcpy(thrust::raw_pointer_cast(d_rowPtrTemp.data() + numDofs), &finalVal, sizeof(int), cudaMemcpyHostToDevice);

        cudaMemcpy(d_rowPtr, thrust::raw_pointer_cast(d_rowPtrTemp.data()),
                   (numDofs + 1) * sizeof(int), cudaMemcpyDeviceToDevice);
        if (d_colInd != nullptr) {
            cudaMemcpy(d_colInd, thrust::raw_pointer_cast(d_allCol.data()),
                       nnz * sizeof(int), cudaMemcpyDeviceToDevice);
        }

        if (d_diagPtr != nullptr && d_colInd != nullptr) {
            thrust::for_each(thrust::device,
                thrust::counting_iterator<int>(0),
                thrust::counting_iterator<int>(numDofs),
                [rowPtr = d_rowPtr, colInd = d_colInd, diagPtr = d_diagPtr] __device__ (int row) {
                    int lo = rowPtr[row];
                    int hi = rowPtr[row + 1];
                    while (lo < hi) {
                        int mid = (lo + hi) >> 1;
                        if (colInd[mid] < row) lo = mid + 1;
                        else hi = mid;
                    }
                    diagPtr[row] = lo;
                });
        }

        return nnz;
    }

    static int buildFullSparsity(
        const KeyType* d_conn0,
        const KeyType* d_conn1,
        const KeyType* d_conn2,
        const KeyType* d_conn3,
        size_t numElements,
        const int* d_nodeToDof,
        int numDofs,
        int* d_rowPtr,
        int* d_colInd,
        int* d_diagPtr = nullptr,
        cudaStream_t stream = 0)
    {
        size_t numEdges = numElements * 16;
        thrust::device_vector<int> d_edgeRow(numEdges);
        thrust::device_vector<int> d_edgeCol(numEdges);

        int blockSize = 256;
        int numBlocks = (numElements + blockSize - 1) / blockSize;
        buildFullEdgeListKernelTet<<<numBlocks, blockSize, 0, stream>>>(
            d_conn0, d_conn1, d_conn2, d_conn3,
            d_nodeToDof, numElements,
            thrust::raw_pointer_cast(d_edgeRow.data()),
            thrust::raw_pointer_cast(d_edgeCol.data()));

        auto new_end = thrust::remove_if(
            thrust::device,
            thrust::make_zip_iterator(thrust::make_tuple(d_edgeRow.begin(), d_edgeCol.begin())),
            thrust::make_zip_iterator(thrust::make_tuple(d_edgeRow.end(), d_edgeCol.end())),
            [] __device__(const thrust::tuple<int, int>& t) { return thrust::get<0>(t) < 0; });
        size_t validEntries = thrust::distance(
            thrust::make_zip_iterator(thrust::make_tuple(d_edgeRow.begin(), d_edgeCol.begin())), new_end);
        d_edgeRow.resize(validEntries);
        d_edgeCol.resize(validEntries);

        thrust::sort(thrust::device,
            thrust::make_zip_iterator(thrust::make_tuple(d_edgeRow.begin(), d_edgeCol.begin())),
            thrust::make_zip_iterator(thrust::make_tuple(d_edgeRow.end(),   d_edgeCol.end())));

        auto unique_end = thrust::unique(thrust::device,
            thrust::make_zip_iterator(thrust::make_tuple(d_edgeRow.begin(), d_edgeCol.begin())),
            thrust::make_zip_iterator(thrust::make_tuple(d_edgeRow.end(),   d_edgeCol.end())));
        int nnz = thrust::distance(
            thrust::make_zip_iterator(thrust::make_tuple(d_edgeRow.begin(), d_edgeCol.begin())), unique_end);
        d_edgeRow.resize(nnz);
        d_edgeCol.resize(nnz);

        thrust::device_vector<int> d_rowCounts(numDofs, 0);
        thrust::for_each(thrust::device, d_edgeRow.begin(), d_edgeRow.end(),
            [counts = thrust::raw_pointer_cast(d_rowCounts.data())] __device__(int row)
            { atomicAdd(&counts[row], 1); });

        thrust::device_vector<int> d_rowPtrTemp(numDofs + 1);
        thrust::exclusive_scan(thrust::device, d_rowCounts.begin(), d_rowCounts.end(), d_rowPtrTemp.begin());
        int lastCount, lastPtr;
        cudaMemcpy(&lastCount, thrust::raw_pointer_cast(d_rowCounts.data() + numDofs - 1), sizeof(int), cudaMemcpyDeviceToHost);
        cudaMemcpy(&lastPtr,   thrust::raw_pointer_cast(d_rowPtrTemp.data() + numDofs - 1), sizeof(int), cudaMemcpyDeviceToHost);
        int finalVal = lastPtr + lastCount;
        cudaMemcpy(thrust::raw_pointer_cast(d_rowPtrTemp.data() + numDofs), &finalVal, sizeof(int), cudaMemcpyHostToDevice);

        cudaMemcpy(d_rowPtr, thrust::raw_pointer_cast(d_rowPtrTemp.data()),
                   (numDofs + 1) * sizeof(int), cudaMemcpyDeviceToDevice);
        if (d_colInd != nullptr)
        {
            cudaMemcpy(d_colInd, thrust::raw_pointer_cast(d_edgeCol.data()),
                       nnz * sizeof(int), cudaMemcpyDeviceToDevice);
        }

        if (d_diagPtr != nullptr && d_colInd != nullptr)
        {
            thrust::for_each(thrust::device,
                thrust::counting_iterator<int>(0),
                thrust::counting_iterator<int>(numDofs),
                [rowPtr = d_rowPtr, colInd = d_colInd, diagPtr = d_diagPtr] __device__(int row)
                {
                    int lo = rowPtr[row];
                    int hi = rowPtr[row + 1];
                    while (lo < hi)
                    {
                        int mid = (lo + hi) >> 1;
                        if (colInd[mid] < row) lo = mid + 1;
                        else hi = mid;
                    }
                    diagPtr[row] = lo;
                });
        }

        return nnz;
    }
};

} // namespace fem
} // namespace mars
