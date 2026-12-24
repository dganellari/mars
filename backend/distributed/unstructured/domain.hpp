#pragma once

#include <tuple>
#include <utility>
#include <cstdlib>
#include <cstdio>
#include <cstdint>

namespace cstone
{
using std::get;
}

// Cornerstone includes
#include "cstone/domain/domain.hpp"
#include "cstone/cuda/cuda_utils.hpp"
#include "cstone/sfc/sfc.hpp"
#include "cstone/domain/assignment.hpp"

#include "domain_cuda_impl.hpp"
#include "mars_sfc_ownership.hpp"
#include "amr/mars_amr_field_migration.hpp"

// stl includes
// #include <adios2.h>
#include <thrust/device_vector.h>
#include <thrust/execution_policy.h>
#include <thrust/extrema.h>
#include <thrust/host_vector.h>
#include <thrust/sort.h>
#include <thrust/unique.h>
#include <thrust/copy.h>
#include <thrust/sequence.h>
#include <thrust/reduce.h>
#include <thrust/scatter.h>
#include <thrust/scan.h>
#include <thrust/fill.h>
#include <thrust/iterator/constant_iterator.h>
#include <thrust/iterator/transform_iterator.h>
#include <thrust/transform_reduce.h>
#include <thrust/iterator/zip_iterator.h>
#include <thrust/tuple.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <limits>
#include <mpi.h>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

// Mars includes
#include "mars.hpp"
#include "mars_globals.hpp"
#include "mars_domain_utils.hpp"
#include "utils/mars_gpu_reduce.hpp"
// #include "mars_read_mesh_adios2.hpp"
#include "mars_read_mesh_binary.hpp"
#include "mars_read_mfem_mesh.hpp"
#include "mars_read_exodus_mesh.hpp"
#include "utils/mars_sideset_lookup.hpp"
#include "utils/mars_sideset_distribution.hpp"

namespace mars
{

template<typename RealType, typename KeyType>
struct SideSetNodeKey
{
    cstone::Box<RealType> box;

    __host__ __device__ KeyType operator()(const ExodusSideSetNode& node) const
    {
        return cstone::sfc3D<cstone::HilbertKey<KeyType>>(RealType(node.x), RealType(node.y), RealType(node.z), box)
            .value();
    }
};

// Element type tags
struct TetTag
{
    static constexpr int NodesPerElement = 4;
    static constexpr const char* Name    = "Tetrahedron";
};

struct HexTag
{
    static constexpr int NodesPerElement = 8;
    static constexpr const char* Name    = "Hexahedron";
};

struct TriTag
{
    static constexpr int NodesPerElement = 3;
    static constexpr const char* Name    = "Triangle";
};

struct QuadTag
{
    static constexpr int NodesPerElement = 4;
    static constexpr const char* Name    = "Quadrilateral";
};

// The smallest and largest coordinate over all ranks, per axis
template<class RealType>
void device_mesh_extent(const RealType* x, const RealType* y, const RealType* z, size_t nodes, MPI_Comm comm,
                        RealType (&lower)[3], RealType (&upper)[3])
{
    const RealType* coordinates[3] = {x, y, z};
    for (int d = 0; d < 3; ++d)
    {
        lower[d] = std::numeric_limits<RealType>::max();
        upper[d] = std::numeric_limits<RealType>::lowest();
        if (nodes)
        {
            auto begin = thrust::device_pointer_cast(coordinates[d]);
            lower[d]   = mars::reduce(begin, begin + nodes, lower[d], thrust::minimum<RealType>());
            upper[d]   = mars::reduce(begin, begin + nodes, upper[d], thrust::maximum<RealType>());
        }
    }
    auto datatype = std::is_same_v<RealType, double> ? MPI_DOUBLE : MPI_FLOAT;
    MPI_Allreduce(MPI_IN_PLACE, lower, 3, datatype, MPI_MIN, comm);
    MPI_Allreduce(MPI_IN_PLACE, upper, 3, datatype, MPI_MAX, comm);
}

template<class RealType>
cstone::Box<RealType>
device_mesh_box(const RealType* x, const RealType* y, const RealType* z, size_t nodes, MPI_Comm comm)
{
    RealType lower[3], upper[3];
    device_mesh_extent(x, y, z, nodes, comm, lower, upper);
    for (int d = 0; d < 3; ++d)
    {
        RealType padding = RealType(0.05) * (upper[d] - lower[d]);
        lower[d] -= padding;
        upper[d] += padding;
    }
    return cstone::Box<RealType>(lower[0], upper[0], lower[1], upper[1], lower[2], upper[2]);
}

// Forward declarations of CUDA kernels
template<typename ElementTag, typename KeyType, typename RealType>
__global__ void findRepresentativeNodesKernel(const KeyType* indices0,
                                              const KeyType* indices1,
                                              const KeyType* indices2,
                                              const KeyType* indices3,
                                              const KeyType* indices4,
                                              const KeyType* indices5,
                                              const KeyType* indices6,
                                              const KeyType* indices7,
                                              const KeyType* sfcCodes,
                                              KeyType* elemToNodeMap,
                                              int numElements);

template<typename ElementTag, typename KeyType, typename RealType>
__global__ void extractRepCoordinatesKernel(const RealType* x,
                                            const RealType* y,
                                            const RealType* z,
                                            const RealType* h,
                                            const KeyType* elemToNodeMap,
                                            RealType* elemX,
                                            RealType* elemY,
                                            RealType* elemZ,
                                            RealType* elemH,
                                            int numElements);

template<typename ElementTag, typename KeyType, typename RealType>
__global__ void computeCharacteristicSizesKernel(const RealType* x,
                                                 const RealType* y,
                                                 const RealType* z,
                                                 const KeyType* indices0,
                                                 const KeyType* indices1,
                                                 const KeyType* indices2,
                                                 const KeyType* indices3,
                                                 const KeyType* indices4,
                                                 const KeyType* indices5,
                                                 const KeyType* indices6,
                                                 const KeyType* indices7,
                                                 int* nodeTetCount,
                                                 RealType* h,
                                                 int numElements);

template<typename KeyType, typename RealType>
__global__ void finalizeCharacteristicSizesKernel(RealType* h, int* nodeTetCount, int numNodes);

template<typename RealType>
__global__ void fillCharacteristicSizesKernel(RealType* d_h, size_t size, RealType value);

// After other forward declarations
template<typename KeyType, typename RealType>
void generateSfcKeys(const RealType* x,
                     const RealType* y,
                     const RealType* z,
                     KeyType* keys,
                     size_t numKeys,
                     const cstone::Box<RealType>& box);

// GPU function to rebuild connectivity with SFC keys
// This will be implemented in domain.cu
// template<typename KeyType, typename SfcConnTple, typename ConnTuple>
// void rebuildElementConnectivity(SfcConnTuple& d_conn_keys_, ConnTuple& d_conn_, size_t newElementCount);

template<typename ElementTag, typename KeyType, typename RealType>
__global__ void buildSfcConnectivity(const KeyType* indices0,
                                     const KeyType* indices1,
                                     const KeyType* indices2,
                                     const KeyType* indices3,
                                     const KeyType* indices4,
                                     const KeyType* indices5,
                                     const KeyType* indices6,
                                     const KeyType* indices7,
                                     const KeyType* nodeSfcCodes,
                                     KeyType* conn_key0,
                                     KeyType* conn_key1,
                                     KeyType* conn_key2,
                                     KeyType* conn_key3,
                                     KeyType* conn_key4,
                                     KeyType* conn_key5,
                                     KeyType* conn_key6,
                                     KeyType* conn_key7,
                                     int numElements);

// Forward declarations for kernels that handle original coordinates
template<typename ElementTag, typename KeyType, typename RealType>
__global__ void extractElementNodeCoordsKernel(const RealType* x,
                                               const RealType* y,
                                               const RealType* z,
                                               const KeyType* idx0,
                                               const KeyType* idx1,
                                               const KeyType* idx2,
                                               const KeyType* idx3,
                                               const KeyType* idx4,
                                               const KeyType* idx5,
                                               const KeyType* idx6,
                                               const KeyType* idx7,
                                               RealType* elemOrigX0, RealType* elemOrigY0, RealType* elemOrigZ0,
                                               RealType* elemOrigX1, RealType* elemOrigY1, RealType* elemOrigZ1,
                                               RealType* elemOrigX2, RealType* elemOrigY2, RealType* elemOrigZ2,
                                               RealType* elemOrigX3, RealType* elemOrigY3, RealType* elemOrigZ3,
                                               RealType* elemOrigX4, RealType* elemOrigY4, RealType* elemOrigZ4,
                                               RealType* elemOrigX5, RealType* elemOrigY5, RealType* elemOrigZ5,
                                               RealType* elemOrigX6, RealType* elemOrigY6, RealType* elemOrigZ6,
                                               RealType* elemOrigX7, RealType* elemOrigY7, RealType* elemOrigZ7,
                                               int numElements);

template<typename ElementTag, typename KeyType, typename RealType>
__global__ void rebuildNodeCoordsFromElementsKernel(
    const KeyType* connKey0, const KeyType* connKey1, const KeyType* connKey2, const KeyType* connKey3,
    const KeyType* connKey4, const KeyType* connKey5, const KeyType* connKey6, const KeyType* connKey7,
    const RealType* elemOrigX0, const RealType* elemOrigY0, const RealType* elemOrigZ0,
    const RealType* elemOrigX1, const RealType* elemOrigY1, const RealType* elemOrigZ1,
    const RealType* elemOrigX2, const RealType* elemOrigY2, const RealType* elemOrigZ2,
    const RealType* elemOrigX3, const RealType* elemOrigY3, const RealType* elemOrigZ3,
    const RealType* elemOrigX4, const RealType* elemOrigY4, const RealType* elemOrigZ4,
    const RealType* elemOrigX5, const RealType* elemOrigY5, const RealType* elemOrigZ5,
    const RealType* elemOrigX6, const RealType* elemOrigY6, const RealType* elemOrigZ6,
    const RealType* elemOrigX7, const RealType* elemOrigY7, const RealType* elemOrigZ7,
    RealType* nodeX, RealType* nodeY, RealType* nodeZ,
    int numElements);

template<typename KeyType>
__global__ void decodeSfcToIntegersKernel(const KeyType* keys, unsigned* x, unsigned* y, unsigned* z, size_t numKeys);

template<typename RealType, typename KeyType>
__global__ void integerToPhysicalKernel(const unsigned* ix,
                                        const unsigned* iy,
                                        const unsigned* iz,
                                        RealType* x,
                                        RealType* y,
                                        RealType* z,
                                        size_t numKeys,
                                        cstone::Box<RealType> box);

template<typename KeyType>
__global__ void convertSfcToNodeIndicesKernel(
    const KeyType* sfcIndices, KeyType* nodeIndices, const KeyType* particleKeys, size_t numElements, size_t numNodes);

// Integer coordinates of a key encoded against box. Mixed-dimension keys give each axis its own number of bits, set by
// the box aspect ratio, so this must be the box the key was encoded with.
template<typename KeyType, typename RealType>
MARS_HOST_DEVICE inline std::tuple<unsigned, unsigned, unsigned> decodeSfcToIntegers(KeyType sfcKey,
                                                                                    const cstone::Box<RealType>& box)
{
    auto [ix, iy, iz] =
        cstone::decodeSfc(cstone::SfcKind<KeyType>(sfcKey), box.getBoxDimBits(cstone::maxTreeLevel<KeyType>{}));
    return std::make_tuple(unsigned(ix), unsigned(iy), unsigned(iz));
}

// Physical position of a key encoded against box; each axis is scaled by its own number of bits
template<typename KeyType, typename RealType>
MARS_HOST_DEVICE inline std::tuple<RealType, RealType, RealType> decodeSfcToPhysical(KeyType sfcKey,
                                                                                     const cstone::Box<RealType>& box)
{
    auto [ix, iy, iz] = decodeSfcToIntegers(sfcKey, box);
    const auto bits   = box.getBoxDimBits(cstone::maxTreeLevel<KeyType>{});

    RealType x = box.xmin() + ix * (RealType(1.0) / ((1u << bits[0]) - 1)) * (box.xmax() - box.xmin());
    RealType y = box.ymin() + iy * (RealType(1.0) / ((1u << bits[1]) - 1)) * (box.ymax() - box.ymin());
    RealType z = box.zmin() + iz * (RealType(1.0) / ((1u << bits[2]) - 1)) * (box.zmax() - box.zmin());
    return std::make_tuple(x, y, z);
}

// MARS_HALO_EXCHANGE=full: node exchanges keep all of cornerstone's halo current (several element layers)
// instead of the one layer that owned rows and own-element loops read.
inline bool nodeHaloExchangeFull()
{
    const char* mode = std::getenv("MARS_HALO_EXCHANGE");
    return mode != nullptr && std::string(mode) == "full";
}

// For drivers whose code was written against the full halo and is not yet checked for reads beyond one
// layer. Call before the domain is built; an explicit MARS_HALO_EXCHANGE set by the user wins.
inline void requestFullNodeHaloExchange() { setenv("MARS_HALO_EXCHANGE", "full", 0); }

// Better: use std::array for compile-time indexing
template<typename KeyType, size_t NodesPerElement>
struct ConnPtrs
{
    const KeyType* ptrs[NodesPerElement];
};

template<typename KeyType, size_t NodesPerElement>
__global__ void
flattenConnectivityKernel(ConnPtrs<KeyType, NodesPerElement> conn, KeyType* flat_keys, size_t numElements);

template<typename KeyType, size_t NodesPerElement, typename ConnTuple, size_t... I>
ConnPtrs<KeyType, NodesPerElement> connPtrsOf(const ConnTuple& conn, std::index_sequence<I...>)
{
    return {{thrust::raw_pointer_cast(std::get<I>(conn).data())...}};
}

namespace line_sfc
{
void representatives(Mode mode, ConnPtrs<uint64_t, 8> conn, const double* x, const double* y, const double* z,
                     size_t n, double* rx, double* ry, double* rz, double* table);
}

// Shortest edge of each element
template<typename ElementTag, typename KeyType, typename RealType>
void shortestEdgeLengths(ConnPtrs<KeyType, ElementTag::NodesPerElement> conn,
                         const RealType* x,
                         const RealType* y,
                         const RealType* z,
                         RealType* length,
                         size_t numElements)
{
    thrust::for_each(thrust::device, thrust::counting_iterator<size_t>(0), thrust::counting_iterator<size_t>(numElements),
                     [=] __device__(size_t e)
                     {
                         auto edge = [&](int a, int b)
                         {
                             KeyType i = conn.ptrs[a][e], j = conn.ptrs[b][e];
                             RealType dx = x[i] - x[j], dy = y[i] - y[j], dz = z[i] - z[j];
                             return sqrt(dx * dx + dy * dy + dz * dz);
                         };
                         RealType shortest;
                         if constexpr (std::is_same_v<ElementTag, HexTag>)
                         {
                             constexpr int edges[12][2] = {{0, 1}, {1, 2}, {2, 3}, {3, 0}, {4, 5}, {5, 6},
                                                           {6, 7}, {7, 4}, {0, 4}, {1, 5}, {2, 6}, {3, 7}};
                             shortest = edge(0, 1);
                             for (int k = 1; k < 12; ++k)
                             {
                                 RealType len = edge(edges[k][0], edges[k][1]);
                                 if (len < shortest) shortest = len;
                             }
                         }
                         else
                         {
                             constexpr int edges[6][2] = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
                             shortest = edge(0, 1);
                             for (int k = 1; k < 6; ++k)
                             {
                                 RealType len = edge(edges[k][0], edges[k][1]);
                                 if (len < shortest) shortest = len;
                             }
                         }
                         length[e] = shortest;
                     });
}

template<typename KeyType>
__global__ void mapSfcToLocalIdKernel(
    const KeyType* sfc_conn, KeyType* local_conn, const KeyType* sorted_sfc, size_t num_elements, size_t num_nodes);

// Multi-block node-identity kernels (defined later in domain.cu). Forward-declared here because
// mapSfcBlockToLocalIdKernel takes only raw pointers -- no mars-namespace argument -> ADL cannot find
// it at the call site in createElementToNodeLocalIdMap.
template<typename KeyType, size_t NodesPerElement>
__global__ void flattenConnKeyBlockKernel(ConnPtrs<KeyType, NodesPerElement> conn, const int* elemBlock,
                                          KeyType* flat_keys, int* flat_blocks, size_t numElements);

template<typename KeyType>
__global__ void mapSfcBlockToLocalIdKernel(const KeyType* sfc_conn, const int* elem_block,
                                           KeyType* local_conn, const KeyType* sorted_sfc,
                                           const int* sorted_block, size_t num_elements, size_t num_nodes);

__global__ void initNodeOwnershipKernel(uint8_t* nodeOwnership, size_t nodeCount);

template<typename KeyType, typename RealType>
__global__ void decodeAllNodesKernel(
    const KeyType* sfcKeys, RealType* x, RealType* y, RealType* z, size_t numNodes, cstone::Box<RealType> box);

// Template struct to select the correct vector type based on accelerator tag
template<typename T, typename AcceleratorTag>
struct VectorSelector
{
    // Default to host vector for any tag
    using type = std::vector<T>;
};

// Specialization for GPU tag - use cornerstone device vector
template<typename T>
struct VectorSelector<T, cstone::execution::Gpu>
{
    using type = cstone::DeviceVector<T>;
};

// Specialization for host tag - use cornerstone host vector
template<typename T>
struct VectorSelector<T, cstone::execution::Cpu>
{
    using type = std::vector<T>;
};

// Helper for creating element connectivity type for device memory
template<typename ElementTag, typename AcceleratorTag, typename T>
struct ConnectivityTupleHelper;

// Specialization for tetrahedra (device)
template<typename AcceleratorTag, typename T>
struct ConnectivityTupleHelper<TetTag, AcceleratorTag, T>
{
    using DeviceVector = typename VectorSelector<T, AcceleratorTag>::type;

    using type = std::tuple<DeviceVector, DeviceVector, DeviceVector, DeviceVector>;
};

// Specialization for hexahedra (device)
template<typename AcceleratorTag, typename T>
struct ConnectivityTupleHelper<HexTag, AcceleratorTag, T>
{
    using DeviceVector = typename VectorSelector<T, AcceleratorTag>::type;

    using type = std::tuple<DeviceVector,
                            DeviceVector,
                            DeviceVector,
                            DeviceVector,
                            DeviceVector,
                            DeviceVector,
                            DeviceVector,
                            DeviceVector>;
};

// Specializations for triangle (device)
template<typename AcceleratorTag, typename T>
struct ConnectivityTupleHelper<TriTag, AcceleratorTag, T>
{
    using DeviceVector = typename VectorSelector<T, AcceleratorTag>::type;

    using type = std::tuple<DeviceVector, DeviceVector, DeviceVector>;
};

// Specializations for quad (device)
template<typename AcceleratorTag, typename T>
struct ConnectivityTupleHelper<QuadTag, AcceleratorTag, T>
{
    using DeviceVector = typename VectorSelector<T, AcceleratorTag>::type;

    using type = std::tuple<DeviceVector, DeviceVector, DeviceVector, DeviceVector>;
};

// Connectivity tuple helper for host vectors - always std::vector regardless of AcceleratorTag
template<typename ElementTag, typename T>
struct HostConnectivityTupleHelper;

// Specialization for tetrahedra (host)
template<typename T>
struct HostConnectivityTupleHelper<TetTag, T>
{
    using HostVector = typename VectorSelector<T, cstone::execution::Cpu>::type;
    using type       = std::tuple<HostVector, HostVector, HostVector, HostVector>;
};

// Specialization for hexahedra (host)
template<typename T>
struct HostConnectivityTupleHelper<HexTag, T>
{
    using HostVector = typename VectorSelector<T, cstone::execution::Cpu>::type;
    using type =
        std::tuple<HostVector, HostVector, HostVector, HostVector, HostVector, HostVector, HostVector, HostVector>;
};

// Specialization for triangles (host)
template<typename T>
struct HostConnectivityTupleHelper<TriTag, T>
{
    using HostVector = typename VectorSelector<T, cstone::execution::Cpu>::type;
    using type       = std::tuple<HostVector, HostVector, HostVector>;
};

// Specialization for quads (host)
template<typename T>
struct HostConnectivityTupleHelper<QuadTag, T>
{
    using HostVector = typename VectorSelector<T, cstone::execution::Cpu>::type;
    using type       = std::tuple<HostVector, HostVector, HostVector, HostVector>;
};

// Forward declaration for helper structs
template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
class ElementDomain;

// Keys of the elements this rank needs as extra halos so that every rank holds the complete element star of the
// nodes it owns (mars_sfc_ownership.hpp). Collective; returns true if any rank needs extra halos. Call between the
// cornerstone sync and the halo exchange of the element properties.
template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
bool requestStarHalos(const ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>& domain,
                      cstone::DeviceVector<KeyType>& haloKeys);

// ============================================================================
// AdjacencyData: Manage node-element and element-node mappings
// Lazily initialized for memory efficiency
// ============================================================================
template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
struct AdjacencyData
{
    static constexpr int NodesPerElement = ElementTag::NodesPerElement;

    template<typename T>
    using DeviceVector            = typename VectorSelector<T, AcceleratorTag>::type;
    using DeviceConnectivityTuple = typename ConnectivityTupleHelper<ElementTag, AcceleratorTag, KeyType>::type;

    // Node-to-Element inverse mapping (CSR format)
    DeviceVector<KeyType> d_nodeToElementOffsets_;
    DeviceVector<KeyType> d_nodeToElementList_;

    // Element-to-Node connectivity with dense local IDs [0...N-1]
    DeviceConnectivityTuple d_conn_local_ids_;

    // Build adjacency structures from parent domain
    AdjacencyData(const ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>& domain);

    void buildNodeToElementMap(const ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>& domain);
    void createElementToNodeLocalIdMap(const ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>& domain);
};

// ============================================================================
// HaloData: Manages halo (ghost) elements and node ownership for MPI ranks
// Only needed in multi-rank simulations
// ============================================================================
template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
struct HaloData
{
    template<typename T>
    using DeviceVector = typename VectorSelector<T, AcceleratorTag>::type;

    // Node ownership: 0=pure ghost (halo only), 1=pure owned (local only), 2=shared (local+halo boundary)
    DeviceVector<uint8_t> d_nodeOwnership_;

    // Cached list of halo element indices for faster iteration
    DeviceVector<KeyType> d_haloElementIndices_;

    // Build halo structures from parent domain
    HaloData(const ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>& domain);

    void buildNodeOwnership(const ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>& domain);
    void buildHaloElementIndices(const ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>& domain);
};

// ============================================================================
// NodeHaloTopology: per-neighbor send/recv lists of LOCAL node IDs for direct
// CUDA-aware MPI exchange of node-DOF arrays (replaces cstone-element-halo
// transport for the per-iteration solve communication path).
//
// Layout:
//   peers_                  list of peer ranks (those we send to or receive from)
//   sendOffsets_[p+1]       CSR offsets into sendNodeIds_ for peer index p
//   sendNodeIds_            flat list of local owned-node IDs to send
//   recvOffsets_[p+1]       CSR offsets into recvNodeIds_ for peer index p
//   recvNodeIds_            flat list of local ghost-node IDs to receive
//
// Exchange: pack via thrust::gather; MPI Isend/Irecv on device pointers
// (CUDA-aware MPI required); scatter via thrust::scatter on receive.
// ============================================================================
// The halo exchanges' MPI tags are a fixed base plus a per-topology epoch. MPI only guarantees tags up to
// MPI_TAG_UB >= 32767 (2^24 - 1 on Cray MPICH), so the epoch wraps: 2^13 distinct epochs keep every
// base (0x4d4d .. 0x5048) + epoch below 32767. Each exchange completes all its requests before it returns,
// so the epoch only has to keep back-to-back exchanges apart, not grow without bound. Unwrapped, a long
// run (~1.7e7 exchanges, ~7000 ldp_fsi coupling intervals) aborted in MPI_Irecv with tag 2^24.
inline int nextHaloEpoch(int epoch) { return (epoch + 1) & ((1 << 13) - 1); }

template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
struct NodeHaloTopology
{
    template<typename T>
    using DeviceVector = typename VectorSelector<T, AcceleratorTag>::type;

    std::vector<int>      peers_;
    std::vector<int>      sendOffsets_;        // size = peers.size() + 1, host
    std::vector<int>      recvOffsets_;
    DeviceVector<int>     sendNodeIds_;        // size = sendOffsets_.back()
    DeviceVector<int>     recvNodeIds_;        // size = recvOffsets_.back()
    // Persistent send/recv staging buffers. Pre-sized in NodeHaloTopology ctor;
    // never resized on hot path. mutable so exchangeNodeHalo() can be const,
    // matching cstone Halos::exchangeHalos pattern; safe because pre-sizing
    // removes the race that bit v1.
    mutable DeviceVector<RealType> sendBuf_;
    mutable DeviceVector<RealType> recvBuf_;
    // Epoch counter for unique MPI tags across multiple exchangeNodeHalo() calls
    // between MPI collectives (matches cstone Halos::haloEpoch_ convention).
    mutable int epoch_{0};

    NodeHaloTopology() = default;
    NodeHaloTopology(const ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>& domain);

    // Device build from cstone's incomingHaloIndices/outgoingHaloIndices, without the
    // host MPI_Allgatherv. buildOnDevice uses it when the domain does not use SFC
    // ownership. MARS_NODEHALO_HOST=1 selects the host path instead; both fill the
    // same fields, so callers do not change.
    void buildFromCstoneHalos(const ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>& domain);

    // SFC node ownership: receive lists from the owner function, send lists from one sparse key exchange
    void buildFromSfcOwner(const ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>& domain);

    // buildFromSfcOwner when the domain uses SFC ownership, buildFromCstoneHalos otherwise
    void buildOnDevice(const ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>& domain);

    // Gate 1 validation: build with both paths and diff per-peer node-id lists.
    // Prints first mismatch to stderr; returns true if identical (after sort).
    static bool validateAgainstHost(const ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>& domain);
};

namespace detail
{
// Pack three nodal arrays together. Reverse traffic follows the same lists
// backwards and may deliver several contributions to one owner.
template<bool Reverse, class Topology, class VectorType, class Buffer>
void exchangeNodeTriplet(const Topology& topo, VectorType& vx, VectorType& vy, VectorType& vz,
                         Buffer& ownerBuffer, Buffer& ghostBuffer, std::vector<MPI_Request>& requests)
{
    using T = typename VectorType::value_type;
    static_assert(std::is_same_v<T, typename Buffer::value_type>);
    static_assert(std::is_same_v<T, double> || std::is_same_v<T, float>);
    const auto& send = Reverse ? topo.recvOffsets_ : topo.sendOffsets_;
    const auto& recv = Reverse ? topo.sendOffsets_ : topo.recvOffsets_;
    const size_t ns = send.empty() ? 0 : size_t(send.back());
    const size_t nr = recv.empty() ? 0 : size_t(recv.back());
    auto& outgoing = Reverse ? ghostBuffer : ownerBuffer;
    auto& incoming = Reverse ? ownerBuffer : ghostBuffer;
    if (outgoing.size() < 3 * ns) outgoing.resize(3 * ns);
    if (incoming.size() < 3 * nr) incoming.resize(3 * nr);

    T* x = thrust::raw_pointer_cast(vx.data());
    T* y = thrust::raw_pointer_cast(vy.data());
    T* z = thrust::raw_pointer_cast(vz.data());
    T* out = thrust::raw_pointer_cast(outgoing.data());
    T* in  = thrust::raw_pointer_cast(incoming.data());
    const int* owners = thrust::raw_pointer_cast(topo.sendNodeIds_.data());
    const int* ghosts = thrust::raw_pointer_cast(topo.recvNodeIds_.data());
    const int* src = Reverse ? ghosts : owners;
    const int* dst = Reverse ? owners : ghosts;
    const int tag = (Reverse ? 0x4d53 : 0x4d52) + topo.epoch_;
    auto type = std::is_same_v<T, double> ? MPI_DOUBLE : MPI_FLOAT;
    auto check = [](int rc) { if (rc != MPI_SUCCESS) MPI_Abort(MPI_COMM_WORLD, rc); };
    requests.clear();
    requests.reserve(2 * topo.peers_.size());
    // MPI counts are signed ints. Consecutive chunks with the same tag arrive in order.
    auto post = [&](bool receive, T* buf, const std::vector<int>& offsets) {
        for (size_t p = 0; p < topo.peers_.size(); ++p)
        {
            const size_t end = 3 * size_t(offsets[p + 1]);
            for (size_t i = 3 * size_t(offsets[p]); i < end;)
            {
                int count = int(std::min(end - i, size_t(std::numeric_limits<int>::max())));
                MPI_Request request;
                if (receive) check(MPI_Irecv(buf + i, count, type, topo.peers_[p], tag, MPI_COMM_WORLD, &request));
                else check(MPI_Isend(buf + i, count, type, topo.peers_[p], tag, MPI_COMM_WORLD, &request));
                requests.push_back(request);
                i += count;
            }
        }
    };

    post(true, in, recv);
    if (ns)
    {
        thrust::for_each(thrust::device, thrust::counting_iterator<size_t>(0), thrust::counting_iterator<size_t>(ns),
                         [src, out, x, y, z] __device__ (size_t i) {
                             int n = src[i];
                             out[3 * i]     = x[n];
                             out[3 * i + 1] = y[n];
                             out[3 * i + 2] = z[n];
                         });
        cudaCheckCall(cudaStreamSynchronize(0));
    }
    post(false, out, send);
    if (!requests.empty()) check(MPI_Waitall(int(requests.size()), requests.data(), MPI_STATUSES_IGNORE));
    topo.epoch_ = nextHaloEpoch(topo.epoch_);
    if (nr)
    {
        thrust::for_each(thrust::device, thrust::counting_iterator<size_t>(0), thrust::counting_iterator<size_t>(nr),
                         [dst, in, x, y, z] __device__ (size_t i) {
                             int n = dst[i];
                             if constexpr (Reverse)
                             {
                                 atomicAdd(&x[n], in[3 * i]);
                                 atomicAdd(&y[n], in[3 * i + 1]);
                                 atomicAdd(&z[n], in[3 * i + 2]);
                             }
                             else
                             {
                                 x[n] = in[3 * i];
                                 y[n] = in[3 * i + 1];
                                 z[n] = in[3 * i + 2];
                             }
                         });
        // A subsequent exchange can immediately reuse this buffer for MPI.
        cudaCheckCall(cudaStreamSynchronize(0));
    }
}
} // namespace detail

// ============================================================================
// CoordinateCache: Pre-decoded node coordinates from SFC keys
// Optional caching to avoid repeated SFC decoding (trading memory for speed)
// ============================================================================
template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
struct CoordinateCache
{
    template<typename T>
    using DeviceVector = typename VectorSelector<T, AcceleratorTag>::type;

    // Cached physical coordinates
    DeviceVector<RealType> d_node_x_;
    DeviceVector<RealType> d_node_y_;
    DeviceVector<RealType> d_node_z_;

    // Build coordinate cache from parent domain
    CoordinateCache(const ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>& domain);
};

// ============================================================================
// OriginalCoordinates: Exact original node coordinates from mesh file
// Alternative to SFC-decoded coordinates for high-precision applications
// ============================================================================
template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
struct OriginalCoordinates
{
    template<typename T>
    using DeviceVector = typename VectorSelector<T, AcceleratorTag>::type;

    // Original coordinates from mesh file (exact precision)
    DeviceVector<RealType> d_node_x_;
    DeviceVector<RealType> d_node_y_;
    DeviceVector<RealType> d_node_z_;

    // Constructor: allocate storage for nodeCount nodes
    OriginalCoordinates(size_t nodeCount);
};

// Cornerstone work goes to the default stream, where MARS launches its own kernels, so the two stay ordered
template<class Exec>
constexpr Exec defaultExecution()
{
    if constexpr (cstone::execution::HaveGpu<Exec>{}) { return cstone::execution::gpuDefaultStream; }
    else { return cstone::execution::cpu; }
}

// Main domain class templated on element type, real type, key type, and accelerator type
template<typename ElementTag     = TetTag,
         typename RealType       = float,
         typename KeyType        = unsigned,
         typename AcceleratorTag = cstone::execution::Gpu>
class ElementDomain
{
    // The Tri/Quad branches below are incomplete (no SFC connectivity, kernel signatures do not
    // match), so reject them at compile time instead of failing inside the implementation.
    static_assert(std::is_same_v<ElementTag, TetTag> || std::is_same_v<ElementTag, HexTag>,
                  "ElementDomain supports TetTag and HexTag only; TriTag/QuadTag are not implemented yet");

public:
    static constexpr int NodesPerElement = ElementTag::NodesPerElement;

    using DomainType = cstone::Domain<KeyType, RealType, AcceleratorTag>;

    // Template alias for appropriate vector types
    template<typename T>
    using DeviceVector = typename VectorSelector<T, AcceleratorTag>::type;

    // Host vector types are always std::vector
    template<typename T>
    using HostVector = typename VectorSelector<T, cstone::execution::Cpu>::type;

    // SoA data structures using tuples - device versions
    using DeviceCoordsTuple       = std::tuple<DeviceVector<RealType>, DeviceVector<RealType>, DeviceVector<RealType>>;
    using DevicePropsTuple        = std::tuple<DeviceVector<RealType>>;
    using DeviceConnectivityTuple = typename ConnectivityTupleHelper<ElementTag, AcceleratorTag, KeyType>::type;
    using DeviceBoundaryTuple     = std::tuple<DeviceVector<uint8_t>>; // (isBoundaryNode)

    // SoA data structures using tuples - host versions
    using HostCoordsTuple       = std::tuple<HostVector<RealType>, HostVector<RealType>, HostVector<RealType>>;
    using HostPropsTuple        = std::tuple<HostVector<RealType>>;
    using HostConnectivityTuple = typename HostConnectivityTupleHelper<ElementTag, KeyType>::type;
    using HostBoundaryTuple     = std::tuple<HostVector<uint8_t>>; // (isBoundaryNode)

    // Constructor from file.
    //
    // periodicAxesMask: bit 0 = X, bit 1 = Y, bit 2 = Z. When non-zero,
    // applies MFEM-style mesh-level periodic identification by rewriting
    // max-face vertex coordinates to match their min-face image. cstone's
    // SFC-based vertex dedup then merges the pair into a single logical
    // vertex automatically, both locally (thrust::unique) and cross-rank
    // (MPI_Allgatherv key-match in the host fallback halo path).
    //
    // periodicBoxLo / periodicBoxHi: the periodic domain bounds. Required
    // when periodicAxesMask != 0; ignored otherwise.
    ElementDomain(const std::string& meshFile, int rank, int numRanks, bool storeOriginalCoords = false,
                  int bucketSize = 64, unsigned bucketSizeFocus = 8,
                  int periodicAxesMask = 0,
                  RealType periodicBoxLo = RealType(0),
                  RealType periodicBoxHi = RealType(0),
                  bool storeSideSets = false, line_sfc::Mode points = line_sfc::Mode::corner);

    // Constructor from mesh data (for MFEM or other formats) - automatically computes bounding box
    ElementDomain(const HostCoordsTuple& h_coords, const HostConnectivityTuple& h_conn,
                  int rank, int numRanks, int bucketSize = 64, bool storeOriginalCoords = false,
                  unsigned bucketSizeFocus = 8);

    // Constructor from mesh data with boundary info - automatically computes bounding box
    ElementDomain(const HostCoordsTuple& h_coords,
                  const HostConnectivityTuple& h_conn,
                  const HostBoundaryTuple& h_boundary,
                  int rank,
                  int numRanks,
                  int bucketSize = 64,
                  unsigned bucketSizeFocus = 8);

    // Constructor from mesh data with explicit bounding box (for backward compatibility)
    ElementDomain(const HostCoordsTuple& h_coords,
                  const HostConnectivityTuple& h_conn,
                  const cstone::Box<RealType>& box,
                  int rank,
                  int numRanks,
                  int bucketSize = 64,
                  unsigned bucketSizeFocus = 8);

    // Device-data constructor (no host round-trip).
    // The caller hands in already-on-device coords + connectivity. Bbox is
    // computed on GPU + MPI. Used for AMR mesh rebuild after refinement.
    // The input vectors are consumed (moved into the domain's owned buffers
    // for sync scratch space; coords are passed straight to sync()).
    // fixedBox: the box to encode the node keys with instead of one fitted to
    // the coordinates, which must lie inside it. Non-conforming AMR keeps the
    // box of the first mesh, so node keys and positions survive rebuilds.
    ElementDomain(DeviceCoordsTuple&& d_coords,
                  DeviceConnectivityTuple&& d_conn,
                  int rank,
                  int numRanks,
                  int bucketSize                        = 64,
                  unsigned bucketSizeFocus              = 8,
                  const cstone::Box<RealType>* fixedBox = nullptr,
                  DeviceVector<KeyType>* generations    = nullptr);

    enum class RefinementKind
    {
        Initial,
        Red,
        Bisection
    };
    RefinementKind refinement_kind() const { return refinement_kind_; }
    void set_refinement_kind(RefinementKind kind) { refinement_kind_ = kind; }
    bool has_refinement_history() const { return refinement_generations_enabled_; }
    const DeviceVector<KeyType>& refinement_generations() const { return d_refinement_generations_; }
    void initialize_refinement_generations()
    {
        if (!refinement_generations_enabled_)
        {
            d_refinement_generations_       = DeviceVector<KeyType>(elementCount_, KeyType(0));
            refinement_generations_enabled_ = true;
        }
    }
    // Six keys per active split entity: node, parent count, sorted parent keys (unused slots are ~0).
    const DeviceVector<KeyType>& refinement_constraints() const { return d_refinement_constraints_; }
    void set_refinement_constraints(DeviceVector<KeyType>&& records) { d_refinement_constraints_ = std::move(records); }

    // Per-phase timings populated by the ctor (in ms, rank-local).
    // All cudaDeviceSynchronize-fenced so they reflect actual elapsed time.
    // Sub-phases sum to ~ctor time minus any unaccounted overhead (logging, etc).
    float readMeshTimeMs   = 0.0f;
    float bboxTimeMs       = 0.0f;
    float h2dTimeMs        = 0.0f;
    float charSizeTimeMs   = 0.0f;
    float syncTimeMs       = 0.0f;
    float nodeHaloTimeMs   = 0.0f;

    // GPU-accelerated calculation of characteristic sizes
    void calculateCharacteristicSizes(const DeviceConnectivityTuple& d_conn_, const DeviceCoordsTuple& d_coords_);

    // Transfer data to GPU for computations
    void transferDataToGPU(const HostCoordsTuple& h_coords_,
                           const HostConnectivityTuple& h_conn_,
                           DeviceCoordsTuple& d_coords_,
                           DeviceConnectivityTuple& d_conn_);

    // Transfer data to GPU for computations (including boundary info)
    void transferDataToGPU(const HostCoordsTuple& h_coords_,
                           const HostConnectivityTuple& h_conn_,
                           const HostBoundaryTuple& h_boundary_,
                           DeviceCoordsTuple& d_coords_,
                           DeviceConnectivityTuple& d_conn_,
                           DeviceBoundaryTuple& d_boundary_);

    // Domain synchronization (following cornerstone API pattern)
    void sync(const DeviceConnectivityTuple& d_conn_, const DeviceCoordsTuple& d_coords_);

    // Resync against a refined mesh WITHOUT reconstructing the cstone Domain.
    // Avoids firing focusTree_.converge() (which is firstCall_-only and dominates
    // AMR rebuild time at scale: ~80% of cstone sync at 977M elements/16 ranks).
    //
    // Contract:
    //   - Replaces the per-instance mesh state (coords, conn, props, sfc keys)
    //   - Recomputes bounding box via MPI_Allreduce (cheap, < 1 ms)
    //   - Resets all lazy-cached sub-objects (adjacency_, halo_, nodeHaloTopo_,
    //     coordCache_, originalCoords_) so they re-init against the new mesh
    //   - Reuses the existing cstone Domain object: subsequent sync() observes
    //     firstCall_=false and skips focusTree_.converge()
    //   - cstone's do-while retry loop in sync() handles the element-count
    //     change via its updateTree convergence check
    //
    // Required for Gordon-Bell scale: at 10^5+ ranks, firstCall_=true is also
    // gated on a host-replicated global octree Allgather, which is the actual
    // scaling wall. Domain reuse eliminates that as well.
    void resyncFromDevice(DeviceCoordsTuple&& d_coords_new,
                          DeviceConnectivityTuple&& d_conn_new);

    // Access to connectivity - template parameter to select index array
    template<int I>
    const DeviceVector<KeyType>& indices() const
    {
        return std::get<I>(d_conn_keys_);
    }

    template<int I>
    DeviceVector<KeyType>& getConnectivity()
    {
        return std::get<I>(d_conn_keys_);
    }

    // Prefer stored physical coordinates; otherwise use the decoded coordinate cache.
    auto getElementNodeCoordinates(size_t elemIdx)
    {
        std::array<RealType, NodesPerElement> x, y, z;

        // Check if we have cached coordinates
        bool hasCachedCoords = (originalCoords_ != nullptr || coordCache_ != nullptr);

        if (hasCachedCoords)
        {
            // Use cached coordinates via local IDs
            const auto& conn_local = getElementToNodeConnectivity();
            const auto corners = std::apply([elemIdx](const auto&... columns) {
                return std::array<KeyType, NodesPerElement>{KeyType(columns[elemIdx])...};
            }, conn_local);
            for (int i = 0; i < NodesPerElement; ++i)
            {
                KeyType localId = corners[i];
                x[i] = getNodeX()[localId];
                y[i] = getNodeY()[localId];
                z[i] = getNodeZ()[localId];
            }
        }
        else
        {
            // Decode from SFC keys on-the-fly
            const auto corners = std::apply([elemIdx](const auto&... columns) {
                return std::array<KeyType, NodesPerElement>{KeyType(columns[elemIdx])...};
            }, d_conn_keys_);
            for (int i = 0; i < NodesPerElement; ++i)
            {
                KeyType sfcKey = corners[i];
                auto [xi, yi, zi] = sfcToPhysicalCoordinate(sfcKey);
                x[i]              = xi;
                y[i]              = yi;
                z[i]              = zi;
            }
        }

        return std::make_tuple(x, y, z);
    }

    // Helper to get local node ID from connectivity (requires adjacency to be built)
    template<int I>
    KeyType getLocalNodeId(size_t elemIdx) const
    {
        static_assert(I >= 0 && I < NodesPerElement, "Index out of range");
        if (elemIdx >= elementCount_) return KeyType(0);
        ensureAdjacency();
        return std::get<I>(adjacency_->d_conn_local_ids_)[elemIdx];
    }

    // Get element/node counts
    // The local node numbering is built on first use; before that nodeCount_ is still the count read from
    // the file, which on several ranks is not the number of nodes the rank holds after the sync.
    std::size_t getNodeCount() const
    {
        ensureSfcMap();
        return nodeCount_;
    }
    std::size_t getElementCount() const { return elementCount_; }

    // Access to cornerstone domain
    DomainType& getDomain() { return *domain_; }
    const DomainType& getDomain() const { return *domain_; }

    // Per-element SFC keys (one per local element, in cstone's local order).
    // Filled by sync(). Spatial marking uses these keys with Cornerstone leaves;
    // mesh refinement generations are carried separately.
    const DeviceVector<KeyType>& getElementSfcCodes() const { return d_elemSfcCodes_; }

    MARS_HOST_DEVICE
    const cstone::Box<RealType>& getBoundingBox() const { return box_; }

    int getPeriodicAxesMask() const { return periodicAxesMask_; }

    // Multi-rank, single-block meshes use SFC node ownership (mars_sfc_ownership.hpp): a node belongs to the rank
    // whose cornerstone SFC range holds it, and sync() completes the element star of every owned node, so each owned
    // row is assembled from all its elements by construction. On a periodic box every rank can also compute the owner
    // of a periodic master from its key (DofSpace). MARS_OWNERSHIP=vote restores the previous scheme
    // (lowest claiming rank among halo peers, with the cornerstone halo search widened by 1.5 as an empirical
    // mitigation); multi-block meshes keep that scheme. MARS_HALO_FACTOR sets the halo search factor in either mode.
    // The choice must be the same on all ranks, so it comes from the environment only. Called right after each
    // domain_ construction; persists across AMR re-syncs.
    void configureHalos()
    {
        if (numRanks_ <= 1 || !domain_) return;
        const char* mode = std::getenv("MARS_OWNERSHIP");
        sfcOwnership_    = numBlocks_ == 1 && !(mode && std::string(mode) == "vote");
        const char* f    = std::getenv("MARS_HALO_FACTOR");
        float factor     = f ? std::strtof(f, nullptr) : (sfcOwnership_ ? 1.0f : 1.5f);
        if (factor > 1.0f) domain_->setHaloFactor(factor);
        if (rank_ == 0)
            std::cout << "[halo] " << (sfcOwnership_ ? "SFC node ownership" : "vote node ownership")
                      << ", halo factor " << std::max(factor, 1.0f) << "\n";
    }

    bool sfcOwnership() const { return sfcOwnership_; }

    // Owner rank of a node key (device-callable); valid after sync() when sfcOwnership() is on
    SfcNodeOwner<KeyType, RealType> sfcNodeOwner() const
    {
        return {box_, sfcBox_, thrust::raw_pointer_cast(d_rankBounds_.data()), numRanks_,
                d_line_metric_.size() ? thrust::raw_pointer_cast(d_line_metric_.data()) : nullptr};
    }

    // Start and end indices for local work assignment
    std::size_t startIndex() const { return domain_->startIndex(); }
    std::size_t endIndex() const { return domain_->endIndex(); }
    std::size_t localElementCount() const { return endIndex() - startIndex(); }
    std::size_t haloElementCount() const { return getElementCount() - localElementCount(); }

    // Getter for halo count
    size_t getHaloElementCount() const
    {
        ensureHalo();
        return halo_->d_haloElementIndices_.size();
    }

    // Get ranges for local elements (can modify in FEM assembly)
    std::pair<size_t, size_t> localElementRange() const { return {startIndex(), endIndex()}; }

    // Get all halo ranges (read-only for FEM)
    std::vector<std::pair<size_t, size_t>> haloElementRanges() const
    {
        std::vector<std::pair<size_t, size_t>> ranges;
        if (startIndex() > 0)
        {
            ranges.emplace_back(0, startIndex()); // Halos before local
        }
        if (endIndex() < getElementCount())
        {
            ranges.emplace_back(endIndex(), getElementCount()); // Halos after local
        }
        return ranges;
    }

    // Check if an element is local (for FEM: can assemble contributions)
    bool isLocalElement(size_t elementIndex) const { return elementIndex >= startIndex() && elementIndex < endIndex(); }

    // Check if an element is a halo (for FEM: read-only, used for stencils)
    bool isHaloElement(size_t elementIndex) const { return !isLocalElement(elementIndex); }

    // Helper methods
    void readMeshDataSoA(const std::string& meshFile, HostCoordsTuple& h_coords_, HostConnectivityTuple& h_conn_);

    // cornerstone gives each rank whole leaves of its global tree. With the default bucket a small mesh has
    // about as many leaves as ranks, and some ranks get no element; at most elements / (8 ranks) per leaf
    // gives every rank several leaves. Large meshes keep the requested bucket. Collective.
    unsigned globalTreeBucket(int requested, unsigned bucketSizeFocus) const
    {
        unsigned long long local = elementCount_, total = 0;
        MPI_Allreduce(&local, &total, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
        const unsigned long long fine = total / (8ull * (unsigned long long)numRanks_);
        return unsigned(std::max<unsigned long long>(bucketSizeFocus, std::min<unsigned long long>(requested, fine)));
    }

    // Real coordinate conversion from SFC
    MARS_HOST_DEVICE std::tuple<RealType, RealType, RealType> sfcToPhysicalCoordinate(KeyType sfcKey) const;
    MARS_HOST_DEVICE RealType sfcToPhysicalCoordinateX(KeyType sfcKey) const;
    MARS_HOST_DEVICE RealType sfcToPhysicalCoordinateY(KeyType sfcKey) const;
    MARS_HOST_DEVICE RealType sfcToPhysicalCoordinateZ(KeyType sfcKey) const;

    // Integer coordinate conversion from SFC (for spatial operations/hashing)
    MARS_HOST_DEVICE std::tuple<unsigned, unsigned, unsigned> sfcToSpatialCoordinate(KeyType sfcKey) const;
    MARS_HOST_DEVICE unsigned sfcToSpatialCoordinateX(KeyType sfcKey) const;
    MARS_HOST_DEVICE unsigned sfcToSpatialCoordinateY(KeyType sfcKey) const;
    MARS_HOST_DEVICE unsigned sfcToSpatialCoordinateZ(KeyType sfcKey) const;

    // On-demand connectivity access
    template<int I>
    DeviceVector<KeyType> getConnectivity() const;
    DeviceConnectivityTuple getConnectivity() const;

    // getter for ownership map (lazy)
    const DeviceVector<uint8_t>& getNodeOwnershipMap() const
    {
        ensureHalo();
        return halo_->d_nodeOwnership_;
    }

    // Public accessor for the per-node halo topology. Needed by helpers that
    // build cross-rank pair tables (e.g. periodic-pair MPI exchange) using
    // cstone's discovered peer set + recv-node-id lists.
    const NodeHaloTopology<ElementTag, RealType, KeyType, AcceleratorTag>&
    getNodeHaloTopology() const
    {
        ensureNodeHaloTopo();
        return *nodeHaloTopo_;
    }

    // getter for halo element indices (lazy)
    const DeviceVector<KeyType>& getHaloElementIndices() const
    {
        ensureHalo();
        return halo_->d_haloElementIndices_;
    }

    // build adjacency after sync (explicit call, no longer in sync())
    void buildAdjacency() { ensureAdjacency(); }

    // optional: explicitly request coordinate caching
    void cacheNodeCoordinates()
    {
        // If using original coordinates, they're already stored - no need to cache
        if (originalCoords_) return;
        ensureCoordinateCache();
    }

    // Keys identify nodes; these arrays retain geometry independently of SFC quantization.
    // The caller supplies every local node in the current key-map order, including deep ghosts.
    void set_physical_coordinates(DeviceCoordsTuple&& coordinates)
    {
        const size_t nodes = getNodeCount();
        amr::require_collectively(std::get<0>(coordinates).size() == nodes &&
            std::get<1>(coordinates).size() == nodes && std::get<2>(coordinates).size() == nodes,
            "Physical coordinate count differs from the node layout", MPI_COMM_WORLD);
        auto physical = std::make_unique<OriginalCoordinates<ElementTag, RealType, KeyType, AcceleratorTag>>(0);
        physical->d_node_x_ = std::move(std::get<0>(coordinates));
        physical->d_node_y_ = std::move(std::get<1>(coordinates));
        physical->d_node_z_ = std::move(std::get<2>(coordinates));
        originalCoords_ = std::move(physical);
        coordCache_.reset();
    }

    // Exchange halo data for DOF vectors (MPI communication to sum shared node contributions)
    template<class... Vectors, class SendBuffer, class ReceiveBuffer>
    void exchangeHalos(std::tuple<Vectors&...> arrays, SendBuffer& sendBuffer, ReceiveBuffer& receiveBuffer) const
    {
        domain_->exchangeHalos(arrays, sendBuffer, receiveBuffer);
    }

    // Debug-gated diagnostic Waitall. Default (MARS_HALO_DEBUG unset): the plain
    // fatal Waitall, behavior unchanged. With MARS_HALO_DEBUG=1: set the comm to
    // MPI_ERRORS_RETURN and, on failure, print the EXACT per-request error so the
    // opaque "PMPI_Waitall: See the MPI_ERROR field" abort becomes actionable --
    //   err="Message truncated"  -> topology send/recv count mismatch (NodeHaloTopology bug)
    //   err=CXI/GPU/registration -> GPUDirect transport / rendezvous (size or resource)
    // tag distinguishes the exchange (0x4d52 fwd, 0x4d53 rev); got_count = elements
    // actually arriving (for truncation it exceeds the posted recv).
    static void waitallDiag(std::vector<MPI_Request>& reqs, MPI_Datatype mpiType)
    {
        if (reqs.empty()) return;
        static const bool dbg = std::getenv("MARS_HALO_DEBUG") != nullptr;
        if (!dbg) { MPI_Waitall((int)reqs.size(), reqs.data(), MPI_STATUSES_IGNORE); return; }
        static const bool once = []{
            MPI_Comm_set_errhandler(MPI_COMM_WORLD, MPI_ERRORS_RETURN); return true; }();
        (void)once;
        std::vector<MPI_Status> st(reqs.size());
        int werr = MPI_Waitall((int)reqs.size(), reqs.data(), st.data());
        if (werr == MPI_SUCCESS) return;
        int rank = 0; MPI_Comm_rank(MPI_COMM_WORLD, &rank);
        for (size_t i = 0; i < reqs.size(); ++i)
        {
            if (st[i].MPI_ERROR == MPI_SUCCESS) continue;
            char es[MPI_MAX_ERROR_STRING]; int len = 0;
            MPI_Error_string(st[i].MPI_ERROR, es, &len);
            int got = -1; MPI_Get_count(&st[i], mpiType, &got);
            std::fprintf(stderr,
                "[halo-dbg] rank %d req %zu src=%d tag=0x%x err=\"%s\" got_count=%d\n",
                rank, i, st[i].MPI_SOURCE, st[i].MPI_TAG, es, got);
        }
        std::fflush(stderr);
        MPI_Abort(MPI_COMM_WORLD, 17);
    }

    // Per-NODE halo exchange built on top of cstone's per-ELEMENT halo.
    //
    // Inputs:
    //   nodeArray  size = nodeCount, holds per-node DOF values. Owned-node slots
    //              must contain authoritative local values; ghost-node slots are
    //              overwritten with their owners' values on return.
    //   nodeToDof  size = nodeCount; node -> DOF index in nodeArray. Pass nullptr
    //              if nodeArray is indexed directly by local node id.
    //
    // Algorithm: pack per-element corner arrays gated by node ownership (sentinel
    // NaN where THIS rank doesn't own the corner node). cstone halo-exchanges the
    // 8/4 corner arrays element-keyed. Unpack writes into ghost-node slots only,
    // and only when the received value is non-sentinel. This guarantees ghost-DOF
    // values come from each ghost node's actual owner rank (not from an
    // intermediate rank that holds the same node as a stale ghost).
    //
    // Correctness invariant: for every ghost node N on this rank, the cstone
    // halo must include at least one element owned by N's owner. Holds for
    // typical FEM partitions where halo width covers full neighbor element layers.
    template<class VectorType>
    void exchangeNodeHalo(VectorType& nodeArray, const int* nodeToDof = nullptr) const
    {
        if (numRanks_ == 1) return;

        using T = typename VectorType::value_type;
        static_assert(std::is_same_v<T, RealType>,
                      "exchangeNodeHalo: vector element type must match domain RealType");

        ensureNodeHaloTopo();
        const auto& topo = *nodeHaloTopo_;

        // Buffers pre-sized in NodeHaloTopology ctor; no hot-path resize.
        size_t sendTotal = topo.sendOffsets_.empty() ? 0 : size_t(topo.sendOffsets_.back());
        size_t recvTotal = topo.recvOffsets_.empty() ? 0 : size_t(topo.recvOffsets_.back());

        // Pack: index-driven gather. No sentinel: the recv list on the peer
        // side determines which slots get overwritten on unpack, so any value
        // we pack here that doesn't correspond to a valid DOF will simply
        // never be read by anyone.
        T*           arr  = thrust::raw_pointer_cast(nodeArray.data());
        const int*   snds = thrust::raw_pointer_cast(topo.sendNodeIds_.data());
        T*           sbuf = thrust::raw_pointer_cast(topo.sendBuf_.data());
        if (sendTotal > 0)
        {
            thrust::for_each(thrust::device,
                              thrust::counting_iterator<size_t>(0),
                              thrust::counting_iterator<size_t>(sendTotal),
                              [arr, snds, sbuf, nodeToDof] __device__ (size_t i) {
                                  int n = snds[i];
                                  int idx = (nodeToDof != nullptr) ? nodeToDof[n] : n;
                                  // idx<0 means node is not a DOF on this rank.
                                  // Pack arr[0] as a placeholder; the corresponding
                                  // recv-side slot (if any) will be filtered the
                                  // same way on unpack so the value is discarded.
                                  sbuf[i] = (idx >= 0) ? arr[idx] : arr[0];
                              });
            cudaCheckCall(cudaDeviceSynchronize());
        }

        // Post recvs and sends. CUDA-aware MPI: pass device pointers directly.
        // Tag = nodeHaloTagBase + epoch_, matching cstone's haloEpoch_ pattern
        // so multiple exchanges between MPI collectives don't tag-collide.
        T*           rbuf = thrust::raw_pointer_cast(topo.recvBuf_.data());
        auto mpiType = std::is_same_v<T, double> ? MPI_DOUBLE : MPI_FLOAT;
        constexpr int nodeHaloTagBase = 0x4d52;  // "MR" — disambiguate from cstone tags
        const int tag = nodeHaloTagBase + topo.epoch_;
        std::vector<MPI_Request> reqs;
        reqs.reserve(2 * topo.peers_.size());

        for (size_t p = 0; p < topo.peers_.size(); ++p)
        {
            int peer = topo.peers_[p];
            int rcnt = topo.recvOffsets_[p+1] - topo.recvOffsets_[p];
            if (rcnt > 0)
            {
                MPI_Request r;
                MPI_Irecv(rbuf + topo.recvOffsets_[p], rcnt, mpiType, peer,
                          tag, MPI_COMM_WORLD, &r);
                reqs.push_back(r);
            }
        }
        for (size_t p = 0; p < topo.peers_.size(); ++p)
        {
            int peer = topo.peers_[p];
            int scnt = topo.sendOffsets_[p+1] - topo.sendOffsets_[p];
            if (scnt > 0)
            {
                MPI_Request r;
                MPI_Isend(sbuf + topo.sendOffsets_[p], scnt, mpiType, peer,
                          tag, MPI_COMM_WORLD, &r);
                reqs.push_back(r);
            }
        }
        waitallDiag(reqs, mpiType);
        topo.epoch_ = nextHaloEpoch(topo.epoch_);

        // Scatter recvBuf into nodeArray[nodeToDof[recvNodeIds]].
        // idx<0 case skipped: the slot was packed by the peer with a placeholder
        // and we don't have a real DOF to write it to.
        const int* rnds = thrust::raw_pointer_cast(topo.recvNodeIds_.data());
        if (recvTotal > 0)
        {
            thrust::for_each(thrust::device,
                              thrust::counting_iterator<size_t>(0),
                              thrust::counting_iterator<size_t>(recvTotal),
                              [arr, rnds, rbuf, nodeToDof] __device__ (size_t i) {
                                  int n = rnds[i];
                                  int idx = (nodeToDof != nullptr) ? nodeToDof[n] : n;
                                  if (idx >= 0) arr[idx] = rbuf[i];
                              });
            cudaCheckCall(cudaDeviceSynchronize());
        }
        return;
    }

    // Block variant of exchangeNodeHalo for ncomp-INTERLEAVED node vectors (dof = node*ncomp + c):
    // one MPI round-trip carries all components (the per-component nodeToDof form costs ncomp
    // round-trips -- measured on the coupled 4-DOF solver, where the Krylov loop exchanges twice
    // per iteration). Additive: separate staging buffers, the topo's scalar buffers are untouched.
    template<class VectorType>
    void exchangeNodeHaloBlock(VectorType& dofArray, int ncomp) const
    {
        if (numRanks_ == 1) return;
        using T = typename VectorType::value_type;
        static_assert(std::is_same_v<T, RealType>,
                      "exchangeNodeHaloBlock: vector element type must match domain RealType");
        ensureNodeHaloTopo();
        const auto& topo = *nodeHaloTopo_;
        size_t sendTotal = topo.sendOffsets_.empty() ? 0 : size_t(topo.sendOffsets_.back());
        size_t recvTotal = topo.recvOffsets_.empty() ? 0 : size_t(topo.recvOffsets_.back());
        if (blockSendBuf_.size() < sendTotal * ncomp) blockSendBuf_.resize(sendTotal * ncomp);
        if (blockRecvBuf_.size() < recvTotal * ncomp) blockRecvBuf_.resize(recvTotal * ncomp);

        T*         arr  = thrust::raw_pointer_cast(dofArray.data());
        const int* snds = thrust::raw_pointer_cast(topo.sendNodeIds_.data());
        T*         sbuf = thrust::raw_pointer_cast(blockSendBuf_.data());
        if (sendTotal > 0)
        {
            thrust::for_each(thrust::device,
                             thrust::counting_iterator<size_t>(0),
                             thrust::counting_iterator<size_t>(sendTotal),
                             [arr, snds, sbuf, ncomp] __device__ (size_t i) {
                                 int n = snds[i];
                                 for (int c = 0; c < ncomp; ++c) sbuf[i * ncomp + c] = arr[(size_t)n * ncomp + c];
                             });
            cudaCheckCall(cudaDeviceSynchronize());
        }
        T*   rbuf    = thrust::raw_pointer_cast(blockRecvBuf_.data());
        auto mpiType = std::is_same_v<T, double> ? MPI_DOUBLE : MPI_FLOAT;
        constexpr int nodeHaloTagBase = 0x4d52;
        const int tag = nodeHaloTagBase + topo.epoch_;
        std::vector<MPI_Request> reqs;
        reqs.reserve(2 * topo.peers_.size());
        for (size_t p = 0; p < topo.peers_.size(); ++p)
        {
            int rcnt = topo.recvOffsets_[p + 1] - topo.recvOffsets_[p];
            if (rcnt > 0)
            {
                MPI_Request r;
                MPI_Irecv(rbuf + (size_t)topo.recvOffsets_[p] * ncomp, rcnt * ncomp, mpiType,
                          topo.peers_[p], tag, MPI_COMM_WORLD, &r);
                reqs.push_back(r);
            }
        }
        for (size_t p = 0; p < topo.peers_.size(); ++p)
        {
            int scnt = topo.sendOffsets_[p + 1] - topo.sendOffsets_[p];
            if (scnt > 0)
            {
                MPI_Request r;
                MPI_Isend(sbuf + (size_t)topo.sendOffsets_[p] * ncomp, scnt * ncomp, mpiType,
                          topo.peers_[p], tag, MPI_COMM_WORLD, &r);
                reqs.push_back(r);
            }
        }
        if (!reqs.empty()) MPI_Waitall((int)reqs.size(), reqs.data(), MPI_STATUSES_IGNORE);
        topo.epoch_ = nextHaloEpoch(topo.epoch_);
        const int* rnds = thrust::raw_pointer_cast(topo.recvNodeIds_.data());
        if (recvTotal > 0)
        {
            thrust::for_each(thrust::device,
                             thrust::counting_iterator<size_t>(0),
                             thrust::counting_iterator<size_t>(recvTotal),
                             [arr, rnds, rbuf, ncomp] __device__ (size_t i) {
                                 int n = rnds[i];
                                 for (int c = 0; c < ncomp; ++c) arr[(size_t)n * ncomp + c] = rbuf[i * ncomp + c];
                             });
            cudaCheckCall(cudaDeviceSynchronize());
        }
    }

    template<class VectorType>
    void exchangeNodeHalo3(VectorType& x, VectorType& y, VectorType& z) const
    {
        if (numRanks_ == 1) return;
        ensureNodeHaloTopo();
        detail::exchangeNodeTriplet<false>(*nodeHaloTopo_, x, y, z, blockSendBuf_, blockRecvBuf_, blockRequests_);
    }

    template<class VectorType>
    void reverseExchangeNodeHaloAdd3(VectorType& x, VectorType& y, VectorType& z) const
    {
        if (numRanks_ == 1) return;
        ensureNodeHaloTopo();
        detail::exchangeNodeTriplet<true>(*nodeHaloTopo_, x, y, z, blockSendBuf_, blockRecvBuf_, blockRequests_);
    }

    // Reverse of exchangeNodeHalo: ghost-side contributions are SUMMED into the
    // owner-side slots on the owning rank. Used by conservative scatter kernels
    // (CVFEM face-flux divergence, mass-conserving advection RHS) where the
    // owner of a node must receive contributions from elements that touch the
    // node but live on a different rank and are NOT in the owner's cstone halo
    // (corner-only neighbors, the case `buildNodeOwnership` calls out).
    //
    // Algorithm:
    //   - Pack ghost-slot values (positions recvNodeIds_) into a buffer sized
    //     recvOffsets_.back() and send to each peer p.
    //   - On each peer the corresponding sendNodeIds_ entry is the LOCAL OWNED
    //     id for the same global node; atomicAdd the received value into the
    //     owner's slot.
    //
    // Postcondition: ghost slots are LEFT UNTOUCHED on this rank (caller decides
    // whether to overwrite them via a follow-up forward exchangeNodeHalo).
    template<class VectorType>
    void reverseExchangeNodeHaloAdd(VectorType& nodeArray, const int* nodeToDof = nullptr) const
    {
        if (numRanks_ == 1) return;

        using T = typename VectorType::value_type;
        static_assert(std::is_same_v<T, RealType>,
                      "reverseExchangeNodeHaloAdd: vector element type must match domain RealType");

        ensureNodeHaloTopo();
        const auto& topo = *nodeHaloTopo_;

        size_t sendTotal = topo.sendOffsets_.empty() ? 0 : size_t(topo.sendOffsets_.back());
        size_t recvTotal = topo.recvOffsets_.empty() ? 0 : size_t(topo.recvOffsets_.back());

        // Reverse: we SEND from ghost slots (recvNodeIds_) and RECV into owned
        // slots (sendNodeIds_). Reuse the pre-sized staging buffers but with
        // their roles swapped: sendBuf_ has length sendTotal (matches the
        // sendNodeIds_ list, which is what we RECV into); recvBuf_ has length
        // recvTotal (matches recvNodeIds_, which is what we SEND from).
        T*           arr   = thrust::raw_pointer_cast(nodeArray.data());
        const int*   rnds  = thrust::raw_pointer_cast(topo.recvNodeIds_.data());
        const int*   snds  = thrust::raw_pointer_cast(topo.sendNodeIds_.data());
        T*           gbuf  = thrust::raw_pointer_cast(topo.recvBuf_.data()); // SEND buffer (length recvTotal)
        T*           obuf  = thrust::raw_pointer_cast(topo.sendBuf_.data()); // RECV buffer (length sendTotal)

        if (recvTotal > 0)
        {
            thrust::for_each(thrust::device,
                              thrust::counting_iterator<size_t>(0),
                              thrust::counting_iterator<size_t>(recvTotal),
                              [arr, rnds, gbuf, nodeToDof] __device__ (size_t i) {
                                  int n = rnds[i];
                                  int idx = (nodeToDof != nullptr) ? nodeToDof[n] : n;
                                  gbuf[i] = (idx >= 0) ? arr[idx] : T(0);
                              });
            cudaCheckCall(cudaDeviceSynchronize());
        }

        auto mpiType = std::is_same_v<T, double> ? MPI_DOUBLE : MPI_FLOAT;
        constexpr int reverseHaloTagBase = 0x4d53;  // "MS" — distinct from forward "MR"
        const int tag = reverseHaloTagBase + topo.epoch_;
        std::vector<MPI_Request> reqs;
        reqs.reserve(2 * topo.peers_.size());

        // Recv from each peer p into our owned-slot staging area (sized by sendOffsets_).
        for (size_t p = 0; p < topo.peers_.size(); ++p)
        {
            int peer = topo.peers_[p];
            int rcnt = topo.sendOffsets_[p+1] - topo.sendOffsets_[p];
            if (rcnt > 0)
            {
                MPI_Request r;
                MPI_Irecv(obuf + topo.sendOffsets_[p], rcnt, mpiType, peer,
                          tag, MPI_COMM_WORLD, &r);
                reqs.push_back(r);
            }
        }
        // Send to each peer p from our ghost-slot staging area (sized by recvOffsets_).
        for (size_t p = 0; p < topo.peers_.size(); ++p)
        {
            int peer = topo.peers_[p];
            int scnt = topo.recvOffsets_[p+1] - topo.recvOffsets_[p];
            if (scnt > 0)
            {
                MPI_Request r;
                MPI_Isend(gbuf + topo.recvOffsets_[p], scnt, mpiType, peer,
                          tag, MPI_COMM_WORLD, &r);
                reqs.push_back(r);
            }
        }
        waitallDiag(reqs, mpiType);
        topo.epoch_ = nextHaloEpoch(topo.epoch_);

        // Atomic-add received contributions into owner-side slots. atomicAdd is
        // needed: multiple peers may send contributions for the same owned node
        // (when several other ranks have it as a ghost).
        if (sendTotal > 0)
        {
            thrust::for_each(thrust::device,
                              thrust::counting_iterator<size_t>(0),
                              thrust::counting_iterator<size_t>(sendTotal),
                              [arr, snds, obuf, nodeToDof] __device__ (size_t i) {
                                  int n = snds[i];
                                  int idx = (nodeToDof != nullptr) ? nodeToDof[n] : n;
                                  if (idx >= 0) atomicAdd(&arr[idx], obuf[i]);
                              });
            cudaCheckCall(cudaDeviceSynchronize());
        }
    }

    // Reverse MIN/MAX fold: like reverseExchangeNodeHaloAdd but combines ghost
    // contributions into the owner slot with MIN (resp. MAX) instead of SUM.
    // Needed by the Barth-Jespersen limiter: an owned boundary node's neighbor
    // min/max must include neighbor elements that live on another rank and are
    // NOT in this rank's cstone halo (corner-only neighbors). SUM would be
    // wrong; min/max is the correct reduction. Call this BEFORE the forward
    // exchangeNodeHalo that publishes the (now complete) owner bounds to ghosts.
    // isMin selects the op; the pack uses +INF (min) / -INF (max) for non-DOF
    // slots so they are no-ops under the reduction.
    template<class VectorType>
    void reverseExchangeNodeHaloMinMax(VectorType& nodeArray, bool isMin,
                                       const int* nodeToDof = nullptr) const
    {
        if (numRanks_ == 1) return;

        using T = typename VectorType::value_type;
        static_assert(std::is_same_v<T, RealType>,
                      "reverseExchangeNodeHaloMinMax: vector element type must match domain RealType");

        ensureNodeHaloTopo();
        const auto& topo = *nodeHaloTopo_;

        size_t sendTotal = topo.sendOffsets_.empty() ? 0 : size_t(topo.sendOffsets_.back());
        size_t recvTotal = topo.recvOffsets_.empty() ? 0 : size_t(topo.recvOffsets_.back());

        T*           arr   = thrust::raw_pointer_cast(nodeArray.data());
        const int*   rnds  = thrust::raw_pointer_cast(topo.recvNodeIds_.data());
        const int*   snds  = thrust::raw_pointer_cast(topo.sendNodeIds_.data());
        T*           gbuf  = thrust::raw_pointer_cast(topo.recvBuf_.data()); // SEND buffer (length recvTotal)
        T*           obuf  = thrust::raw_pointer_cast(topo.sendBuf_.data()); // RECV buffer (length sendTotal)

        // Identity element for the reduction: a non-DOF slot must not perturb it.
        const T ident = isMin ? std::numeric_limits<T>::infinity()
                              : -std::numeric_limits<T>::infinity();

        if (recvTotal > 0)
        {
            thrust::for_each(thrust::device,
                              thrust::counting_iterator<size_t>(0),
                              thrust::counting_iterator<size_t>(recvTotal),
                              [arr, rnds, gbuf, nodeToDof, ident] __device__ (size_t i) {
                                  int n = rnds[i];
                                  int idx = (nodeToDof != nullptr) ? nodeToDof[n] : n;
                                  gbuf[i] = (idx >= 0) ? arr[idx] : ident;
                              });
            cudaCheckCall(cudaDeviceSynchronize());
        }

        auto mpiType = std::is_same_v<T, double> ? MPI_DOUBLE : MPI_FLOAT;
        constexpr int minmaxHaloTagBase = 0x4d4d;  // "MM" — distinct from add/forward tags
        const int tag = minmaxHaloTagBase + topo.epoch_;
        std::vector<MPI_Request> reqs;
        reqs.reserve(2 * topo.peers_.size());

        for (size_t p = 0; p < topo.peers_.size(); ++p)
        {
            int peer = topo.peers_[p];
            int rcnt = topo.sendOffsets_[p+1] - topo.sendOffsets_[p];
            if (rcnt > 0)
            {
                MPI_Request r;
                MPI_Irecv(obuf + topo.sendOffsets_[p], rcnt, mpiType, peer,
                          tag, MPI_COMM_WORLD, &r);
                reqs.push_back(r);
            }
        }
        for (size_t p = 0; p < topo.peers_.size(); ++p)
        {
            int peer = topo.peers_[p];
            int scnt = topo.recvOffsets_[p+1] - topo.recvOffsets_[p];
            if (scnt > 0)
            {
                MPI_Request r;
                MPI_Isend(gbuf + topo.recvOffsets_[p], scnt, mpiType, peer,
                          tag, MPI_COMM_WORLD, &r);
                reqs.push_back(r);
            }
        }
        waitallDiag(reqs, mpiType);
        topo.epoch_ = nextHaloEpoch(topo.epoch_);

        // Combine received contributions into owner slots with min/max via a
        // decoded-double CAS loop (atomicMin/Max for floating point are not
        // built in). Multiple peers may target the same owned node.
        if (sendTotal > 0)
        {
            thrust::for_each(thrust::device,
                              thrust::counting_iterator<size_t>(0),
                              thrust::counting_iterator<size_t>(sendTotal),
                              [arr, snds, obuf, nodeToDof, isMin] __device__ (size_t i) {
                                  int n = snds[i];
                                  int idx = (nodeToDof != nullptr) ? nodeToDof[n] : n;
                                  if (idx < 0) return;
                                  T val = obuf[i];
                                  // CAS loop comparing as the real value (sign-correct).
                                  if constexpr (std::is_same_v<T, double>) {
                                      unsigned long long* a =
                                          reinterpret_cast<unsigned long long*>(&arr[idx]);
                                      unsigned long long old = *a, assumed;
                                      do {
                                          double cur = __longlong_as_double((long long)old);
                                          if (isMin ? (cur <= val) : (cur >= val)) break;
                                          assumed = old;
                                          old = atomicCAS(a, assumed,
                                                          (unsigned long long)__double_as_longlong(val));
                                      } while (assumed != old);
                                  } else {
                                      unsigned int* a = reinterpret_cast<unsigned int*>(&arr[idx]);
                                      unsigned int old = *a, assumed;
                                      do {
                                          float cur = __int_as_float((int)old);
                                          if (isMin ? (cur <= val) : (cur >= val)) break;
                                          assumed = old;
                                          old = atomicCAS(a, assumed,
                                                          (unsigned int)__float_as_int(val));
                                      } while (assumed != old);
                                  }
                              });
            cudaCheckCall(cudaDeviceSynchronize());
        }
    }

    template<class VectorType>
    void reverseExchangeNodeHaloMin(VectorType& a, const int* n2d = nullptr) const
    { reverseExchangeNodeHaloMinMax(a, true,  n2d); }
    template<class VectorType>
    void reverseExchangeNodeHaloMax(VectorType& a, const int* n2d = nullptr) const
    { reverseExchangeNodeHaloMinMax(a, false, n2d); }

    // Device connectivity functions
    template<int I>
    __device__ KeyType getConnectivityDevice(size_t elementIndex) const;

    int numRanks() const { return numRanks_; }
    int rank() const { return rank_; }

    //! Returns the map from a dense local node ID to its sparse global SFC Key.
    const DeviceVector<KeyType>& getLocalToGlobalSfcMap() const
    {
        ensureSfcMap();
        return d_localToGlobalSfcMap_;
    }

    // Block-aware node identity accessors. numBlocks() == 1 (default) is the single-block fast path;
    // > 1 keeps coincident nodes on different element blocks separate (non-conformal / FSI). See
    // internal-notes/NODE_IDENTITY_FOUNDATION.md.
    //
    // OPT-IN via MARS_BLOCK_NODE_IDENTITY (see blockNodeIdentityEnabled): a mesh can carry several
    // element blocks that are perfectly CONFORMAL -- pure material tagging -- and splitting their
    // shared nodes would silently duplicate DOFs along every internal block boundary. Only a run that
    // really wants the blocks separated (non-conformal cut, FSI fluid/solid) asks for it, so
    // numBlocks() stays 1 for every existing run regardless of how many blocks the file has.
    int numBlocks() const { return numBlocks_; }
    const DeviceVector<int>& elementBlocks() const { return d_elemBlock_; }
    const DeviceVector<int>& getLocalToGlobalBlock() const { return d_localToGlobalBlock_; }

    // WARNING: this is the EXODUS-READER node order (the pre-SFC-sort numbering
    // from mesh read), NOT the runtime node index. Runtime arrays (coords,
    // ownership, node_to_dof, solver fields) are indexed by the SFC-sorted local
    // id. Do NOT use this map to index runtime arrays or to resolve boundary
    // nodes -- that silently hits the wrong nodes on >1 rank. To map an Exodus
    // node to its runtime local id, use resolveSideSetNodesToLocal() (by
    // coordinate). Kept only for legacy/debug.
    const DeviceVector<KeyType>& getExodusReaderNodeMap() const { return d_localToGlobalNodeMap_; }

    // Resolve boundary/side-set nodes (given by COORDINATE) to their runtime
    // SFC-sorted local ids -- the index every runtime array uses. Each coord is
    // turned into the same Hilbert key the domain computed on device (identical
    // cstone::sfc3D + global box), then located in the sorted SFC map by binary
    // search. A coord not present on this rank (key not found) is skipped, so
    // each rank returns only the nodes it actually holds (owned or ghost) --
    // mirroring a per-rank side-set resolution. Host-side; call once at setup.
    // Same as above but keeps alignment with `coords`: a coord not local to
    // this rank yields -1 (instead of being dropped). Use when you need the
    // result index to line up 1:1 with the input (e.g. per-face lookups).
    // block >= 0 (with a multi-block domain) resolves to the node on THAT element block: two
    // coincident interface nodes share a key, so the sorted map holds them as a consecutive
    // (key, block) run; we lower_bound to the run start then scan for the requested block. block < 0
    // (default) is the original key-only behavior -- byte-identical for single-block domains.
    std::vector<int>
    resolveSideSetNodesToLocalKeepMisses(const std::vector<std::array<double, 3>>& coords, int block = -1) const
    {
        ensureSfcMap();
        std::vector<KeyType> hostSfc(d_localToGlobalSfcMap_.size());
        thrust::copy(thrust::device_pointer_cast(d_localToGlobalSfcMap_.data()),
                     thrust::device_pointer_cast(d_localToGlobalSfcMap_.data()
                                                 + d_localToGlobalSfcMap_.size()),
                     hostSfc.begin());

        const bool blockAware = (block >= 0) && (numBlocks_ > 1);
        std::vector<int> hostBlk;
        if (blockAware)
        {
            hostBlk.resize(d_localToGlobalBlock_.size());
            thrust::copy(thrust::device_pointer_cast(d_localToGlobalBlock_.data()),
                         thrust::device_pointer_cast(d_localToGlobalBlock_.data()
                                                     + d_localToGlobalBlock_.size()),
                         hostBlk.begin());
        }

        using HKey = cstone::HilbertKey<KeyType>;
        static const bool ssDbg = std::getenv("MARS_SS_RESOLVE_DEBUG") != nullptr;
        size_t ssMisses = 0;
        std::vector<int> local(coords.size(), -1);
        for (size_t i = 0; i < coords.size(); ++i)
        {
            const auto& c = coords[i];
            KeyType key = cstone::sfc3D<HKey>(RealType(c[0]), RealType(c[1]),
                                              RealType(c[2]), box_).value();
            auto it = std::lower_bound(hostSfc.begin(), hostSfc.end(), key);
            if (it == hostSfc.end() || *it != key)
            {
                // MARS_SS_RESOLVE_DEBUG: a side-set coord that encodes to a key absent from the
                // local map. The runtime node coords are DECODED from these keys, so the key is
                // the identity -- a miss means re-encoding the file coord did not reproduce the
                // key stored at mesh-read time. Print the bracketing map keys: a delta in the
                // LOW bits means the coord fell in a neighbouring quantization cell (fix = a
                // tolerance / nearest-node fallback); a large delta means something structural
                // (different box, different coords, or the node is genuinely not here).
                if (ssDbg && ssMisses < 10 && rank_ == 0)
                {
                    size_t pos = size_t(it - hostSfc.begin());
                    KeyType lo = (pos > 0) ? hostSfc[pos - 1] : KeyType(0);
                    KeyType hi = (it != hostSfc.end()) ? *it : KeyType(0);
                    std::cout << "  [ss-miss] coord=(" << c[0] << ", " << c[1] << ", " << c[2]
                              << ")  key=" << key
                              << "  prev=" << lo << " (key-prev=" << (key - lo) << ")"
                              << "  next=" << hi << " (next-key=" << (hi - key) << ")\n";
                }
                ++ssMisses;
                continue;
            }
            int pos = int(it - hostSfc.begin());
            if (blockAware)
            {
                while (pos < int(hostSfc.size()) && hostSfc[pos] == key)
                {
                    if (hostBlk[pos] == block) break;
                    ++pos;
                }
                if (pos >= int(hostSfc.size()) || hostSfc[pos] != key)
                    continue;  // key present, but not on the requested block on this rank
            }
            local[i] = pos;
        }
        if (ssDbg && rank_ == 0)
            std::cout << "  [ss-miss] " << ssMisses << " of " << coords.size()
                      << " side-set coords did not resolve to a local node key\n";
        return local;
    }

    std::vector<int>
    resolveSideSetNodesToLocal(const std::vector<std::array<double, 3>>& coords, int block = -1) const
    {
        std::vector<int> withMisses = resolveSideSetNodesToLocalKeepMisses(coords, block);
        std::vector<int> local;
        local.reserve(withMisses.size());
        for (int id : withMisses) if (id >= 0) local.push_back(id);
        return local;
    }

    //! Returns the Element->Node connectivity table using dense local node IDs (lazy).
    const DeviceConnectivityTuple& getElementToNodeConnectivity() const
    {
        ensureAdjacency();
        return adjacency_->d_conn_local_ids_;
    }

    //! Returns the offsets for the Node->Element CSR map (lazy).
    const DeviceVector<KeyType>& getNodeToElementOffsets() const
    {
        ensureAdjacency();
        return adjacency_->d_nodeToElementOffsets_;
    }

    //! Returns the list for the Node->Element CSR map (lazy).
    const DeviceVector<KeyType>& getNodeToElementList() const
    {
        ensureAdjacency();
        return adjacency_->d_nodeToElementList_;
    }

    //! Returns cached node coordinates (lazy, initializes if not already cached).
    const DeviceVector<RealType>& getNodeX() const
    {
        if (originalCoords_) {
            return originalCoords_->d_node_x_;
        }
        ensureCoordinateCache();
        return coordCache_->d_node_x_;
    }

    const DeviceVector<RealType>& getNodeY() const
    {
        if (originalCoords_) {
            return originalCoords_->d_node_y_;
        }
        ensureCoordinateCache();
        return coordCache_->d_node_y_;
    }

    const DeviceVector<RealType>& getNodeZ() const
    {
        if (originalCoords_) {
            return originalCoords_->d_node_z_;
        }
        ensureCoordinateCache();
        return coordCache_->d_node_z_;
    }

    //! Returns boundary node flags (true if node is on boundary).
    const DeviceVector<uint8_t>& getBoundaryNodes() const { return std::get<0>(d_boundary_); }

    //! Returns true if boundary information is available.
    bool hasBoundaryInfo() const { return std::get<0>(d_boundary_).size() > 0; }

    // ---- Optional side-set storage (distributed during file construction) ----
    // Each named side set keeps d_keys (SFC keys in the current box) and d_local (the runtime local
    // node ids the hot path uses). Both hold only the nodes this rank actually
    // resolves (hits); misses are dropped. A name present in the mesh but with
    // zero local hits on this rank still has an entry, with empty vectors, so
    // the getters always return a valid reference.

    //! True when side-set storage is enabled and at least one set resolved here.
    bool hasSideSets() const
    {
        ensureSideSets();
        return storeSideSets_ && !sideSets_.empty();
    }

    //! Names of all side sets read from the mesh (those present on any rank).
    std::vector<std::string> sideSetNames() const
    {
        ensureSideSets();
        std::vector<std::string> names;
        names.reserve(sideSets_.size());
        for (const auto& kv : sideSets_) names.push_back(kv.first);
        return names;
    }

    //! True if the named side set exists (it may still hold 0 local nodes here).
    bool hasSideSet(const std::string& name) const
    {
        ensureSideSets();
        return sideSets_.find(name) != sideSets_.end();
    }

    //! Local node ids for a side set. Throws std::out_of_range on unknown name.
    const DeviceVector<int>& sideSetNodes(const std::string& name) const
    {
        ensureSideSets();
        return sideSets_.at(name).d_local;
    }

    //! SFC keys for a side set. Throws std::out_of_range on unknown name.
    const DeviceVector<KeyType>& sideSetNodeKeys(const std::string& name) const
    {
        ensureSideSets();
        return sideSets_.at(name).d_keys;
    }

    bool has_side_set_face_keys(const std::string& name) const
    {
        ensureSideSets();
        return sideSets_.at(name).has_faces;
    }

    // Three keys per tetrahedron face. Node-only sets cannot define face ancestry.
    const DeviceVector<KeyType>& side_set_face_keys(const std::string& name) const
    {
        ensureSideSets();
        return sideSets_.at(name).d_face_keys;
    }

    void set_side_set_from_face_keys(const std::string& name, DeviceVector<KeyType> faces)
        requires(std::is_same_v<ElementTag, TetTag>)
    {
        if (numBlocks_ != 1 || faces.size() % 3)
            throw std::invalid_argument("Face-key side sets require single-block triangle triples");
        ensureSfcMap();
        SideSetEntry entry;
        entry.has_faces   = true;
        entry.d_face_keys = std::move(faces);
        if (entry.d_face_keys.empty())
        {
            sideSets_[name] = std::move(entry);
            storeSideSets_ = sideSetsBuilt_ = true;
            return;
        }
        if (d_localToGlobalSfcMap_.size() > size_t(std::numeric_limits<int>::max()))
            throw std::overflow_error("Side-set node indices exceed int capacity");
        entry.d_keys = entry.d_face_keys;
        auto begin   = thrust::device_pointer_cast(entry.d_keys.data());
        auto end     = begin + entry.d_keys.size();
        thrust::sort(thrust::device, begin, end);
        auto unique_end = thrust::unique(thrust::device, begin, end);
        entry.d_keys.resize(unique_end - begin);
        entry.d_local.resize(entry.d_keys.size());
        auto keys        = entry.d_keys.data();
        auto local       = entry.d_local.data();
        auto domain_keys = d_localToGlobalSfcMap_.data();
        size_t nodes     = d_localToGlobalSfcMap_.size();
        thrust::for_each_n(thrust::device, thrust::counting_iterator<size_t>(0), entry.d_keys.size(),
                           [=] __device__(size_t i)
                           {
                               size_t lo = 0, hi = nodes;
                               while (lo < hi)
                               {
                                   size_t mid = lo + (hi - lo) / 2;
                                   if (domain_keys[mid] < keys[i])
                                       lo = mid + 1;
                                   else
                                       hi = mid;
                               }
                               local[i] = lo < nodes && domain_keys[lo] == keys[i] ? int(lo) : -1;
                           });
        if (mars::countIf(thrust::device_pointer_cast(local), thrust::device_pointer_cast(local) + entry.d_local.size(),
                          [] __device__(int i) { return i < 0; }))
            throw std::invalid_argument("Face-key side set contains a node absent from this domain");
        sideSets_[name] = std::move(entry);
        storeSideSets_  = true;
        sideSetsBuilt_  = true;
    }

    //! Re-inject a side set from its SFC keys onto the CURRENT domain. AMR carry-through: adaptMesh
    //! rebuilds a fresh DEVICE-constructed domain without an Exodus file.
    //! Keys must already use this domain's current box; a box change requires re-encoding.
    //! Resolve each key to a local id, dropping misses as in the coordinate resolver.
    //! Injected sets are ready for local getters without another file read or MPI exchange.
    // block >= 0 (multi-block domain): resolve each key to the node on THAT block by scanning the
    // consecutive (key, block) run in the sorted map (mirrors resolveSideSetNodesToLocalKeepMisses).
    // block < 0 (default) is the original key-only behavior -- byte-identical for single-block domains.
    void setSideSetFromKeys(const std::string& name, const std::vector<KeyType>& keys, int block = -1)
    {
        ensureSfcMap();
        std::vector<KeyType> hostSfc(d_localToGlobalSfcMap_.size());
        thrust::copy(thrust::device_pointer_cast(d_localToGlobalSfcMap_.data()),
                     thrust::device_pointer_cast(d_localToGlobalSfcMap_.data() + d_localToGlobalSfcMap_.size()),
                     hostSfc.begin());

        const bool blockAware = (block >= 0) && (numBlocks_ > 1);
        std::vector<int> hostBlk;
        if (blockAware) {
            hostBlk.resize(d_localToGlobalBlock_.size());
            thrust::copy(thrust::device_pointer_cast(d_localToGlobalBlock_.data()),
                         thrust::device_pointer_cast(d_localToGlobalBlock_.data() + d_localToGlobalBlock_.size()),
                         hostBlk.begin());
        }

        std::vector<KeyType> hitKeys; std::vector<int> hitLocal;
        hitKeys.reserve(keys.size()); hitLocal.reserve(keys.size());
        for (KeyType key : keys) {
            auto it = std::lower_bound(hostSfc.begin(), hostSfc.end(), key);   // SFC map is sorted; local id == position
            if (it == hostSfc.end() || *it != key) continue;
            int pos = int(it - hostSfc.begin());
            if (blockAware) {
                while (pos < int(hostSfc.size()) && hostSfc[pos] == key) {
                    if (hostBlk[pos] == block) break;
                    ++pos;
                }
                if (pos >= int(hostSfc.size()) || hostSfc[pos] != key) continue;  // not on the requested block here
            }
            hitKeys.push_back(key); hitLocal.push_back(pos);
        }
        SideSetEntry e;
        e.d_keys.resize(hitKeys.size()); e.d_local.resize(hitLocal.size());
        if (!hitKeys.empty()) {
            thrust::copy(hitKeys.begin(), hitKeys.end(), thrust::device_pointer_cast(e.d_keys.data()));
            thrust::copy(hitLocal.begin(), hitLocal.end(), thrust::device_pointer_cast(e.d_local.data()));
        }
        sideSets_[name] = std::move(e);
        storeSideSets_ = true;
        sideSetsBuilt_ = true;
    }

private:
    int rank_;
    int numRanks_;
    std::unique_ptr<DomainType> domain_;
    std::size_t elementCount_ = 0;
    std::size_t nodeCount_    = 0;

    // The owner lookup needs the same partition map after Cornerstone redistributes cells.
    line_sfc::Mode points_ = line_sfc::Mode::corner;
    DeviceVector<double> d_line_metric_;

    // Flag to store original coordinates instead of SFC-decoded coords
    bool storeOriginalCoords_ = false;

    // Opt-in: keep the Exodus side sets as device-resident members so consumers
    // (FEM/FSI/viz) get the local boundary node lists without re-reading the
    // file. The file ctor retains meshFile_ for collective reload after resync;
    // device/host ctors leave it empty and receive boundary sets by injection.
    bool storeSideSets_ = false;
    std::string meshFile_;

    // Keys identify nodes in the current box. Face triples preserve tetrahedral
    // boundary ancestry; AMR re-encodes them when the bounding box changes.
    struct SideSetEntry
    {
        DeviceVector<KeyType> d_keys;
        DeviceVector<int>     d_local;
        DeviceVector<KeyType> d_face_keys;
        bool has_faces = false;
    };
    std::map<std::string, SideSetEntry> sideSets_;
    bool sideSetsBuilt_ = false;

    // Core mesh data (always allocated)
    // element unique identifiers (SFC codes)
    DeviceVector<KeyType> d_elemSfcCodes_;

    // Device data in SoA format
    DevicePropsTuple d_props_; // (h)
    DeviceConnectivityTuple
        d_conn_keys_; // (sfc_i0, sfc_i1, sfc_i2, ...) depends on element type; store sfc instead of coordinates
    DeviceBoundaryTuple d_boundary_; // (isBoundaryNode) - optional boundary node flags
    // TODO: check if domain_->box() is a device function in cstone to avoid storing box_ here
    cstone::Box<RealType> box_; // bounding box for the domain
    // Per-axis periodicity (bit 0 = X, 1 = Y, 2 = Z). Set from the file ctor's
    // periodicAxesMask; reused when box_ is rebuilt during AMR resync so the
    // periodic boundary flags survive re-partitioning. 0 = fully open (default,
    // non-periodic) -- cavity / channel / wing are unaffected.
    int periodicAxesMask_ = 0;

    // SFC node ownership (configureHalos). d_rankBounds_ and sfcBox_ are cornerstone's replicated assignment and
    // box from the last sync; they define the owner of every node.
    bool sfcOwnership_ = false;
    DeviceVector<KeyType> d_rankBounds_;
    cstone::Box<RealType> sfcBox_{0, 1};

    // useful mapping from element to node indices
    DeviceVector<KeyType> d_elemToNodeMap_;

    // Lazily-initialized components (allocated on demand)
    // Maps a dense local node ID [0...N-1] to its sparse global SFC Key
    DeviceVector<KeyType> d_localToGlobalSfcMap_;

    // Maps a dense local node ID [0...N-1] to its global node index
    DeviceVector<KeyType> d_localToGlobalNodeMap_;

    // Block-aware node identity (non-conformal / FSI foundation). numBlocks_ == 1 is the
    // single-block fast path: identity = SFC key, pure radix dedup, no block arrays retained
    // (byte-identical to the pre-existing behavior). numBlocks_ > 1 makes identity = (key, block)
    // so two coincident nodes on different element blocks (e.g. fluid vs solid at an interface)
    // stay separate. d_elemBlock_ is per-element (rides the SFC sort in sync); d_localToGlobalBlock_
    // is per-node, parallel to d_localToGlobalSfcMap_. Both empty when single-block.
    // See internal-notes/NODE_IDENTITY_FOUNDATION.md.
    int numBlocks_ = 1;
    DeviceVector<int> d_elemBlock_;
    DeviceVector<int> d_localToGlobalBlock_;

    DeviceVector<KeyType> d_refinement_generations_;
    DeviceVector<KeyType> d_refinement_constraints_;
    bool refinement_generations_enabled_ = false;
    RefinementKind refinement_kind_      = RefinementKind::Initial;

    // Read once; every rank must agree on the block-aware identity option because
    // numBlocks_ > 1 selects the block-aware collective sync (one extra co-moved property) -- ranks
    // disagreeing here would mismatch the MPI exchange.
    static bool blockNodeIdentityEnabled()
    {
        static const bool on = std::getenv("MARS_BLOCK_NODE_IDENTITY") != nullptr;
        return on;
    }

    // Friend declarations to allow helper structs access to private members
    friend struct AdjacencyData<ElementTag, RealType, KeyType, AcceleratorTag>;
    friend struct HaloData<ElementTag, RealType, KeyType, AcceleratorTag>;
    friend struct NodeHaloTopology<ElementTag, RealType, KeyType, AcceleratorTag>;
    friend struct CoordinateCache<ElementTag, RealType, KeyType, AcceleratorTag>;
    friend struct OriginalCoordinates<ElementTag, RealType, KeyType, AcceleratorTag>;

    // Free-function builder for NodeHaloTopology's host path needs access to halo_ and friends.
    template<typename ET, typename RT, typename KT, typename AT>
    friend void buildNodeHaloTopologyHostPath(NodeHaloTopology<ET, RT, KT, AT>& topo,
                                              const ElementDomain<ET, RT, KT, AT>& domain);

    mutable std::unique_ptr<AdjacencyData<ElementTag, RealType, KeyType, AcceleratorTag>> adjacency_;
    mutable std::unique_ptr<HaloData<ElementTag, RealType, KeyType, AcceleratorTag>> halo_;
    mutable std::unique_ptr<NodeHaloTopology<ElementTag, RealType, KeyType, AcceleratorTag>> nodeHaloTopo_;
    // Interleaved and three-array exchanges reuse the same staging buffers.
    mutable DeviceVector<RealType> blockSendBuf_, blockRecvBuf_;
    mutable std::vector<MPI_Request> blockRequests_;
    mutable std::unique_ptr<CoordinateCache<ElementTag, RealType, KeyType, AcceleratorTag>> coordCache_;
    mutable std::unique_ptr<OriginalCoordinates<ElementTag, RealType, KeyType, AcceleratorTag>> originalCoords_;

    void initializeConnectivityKeys();

    // Cornerstone's replicated assignment (numRanks + 1 keys) is host data; the node owner needs it on the device
    void updateSfcOwner()
    {
        const auto& assignment = domain_->assignment();
        std::vector<KeyType> h_bounds(numRanks_ + 1);
        for (int r = 0; r <= numRanks_; ++r)
            h_bounds[r] = assignment[r];
        d_rankBounds_.resize(numRanks_ + 1);
        cudaCheckCall(cudaMemcpy(thrust::raw_pointer_cast(d_rankBounds_.data()), h_bounds.data(),
                                 h_bounds.size() * sizeof(KeyType), cudaMemcpyHostToDevice));
        sfcBox_ = domain_->box();
    }

    // Helper method for creating SFC map
    void createLocalToGlobalSfcMap();

public:
    // Nodes are identified by their SFC key. Mixed-dimension keys have the same resolution on every axis, the longest
    // box side over 2^maxTreeLevel, so two nodes closer than that along a short axis would share a key and be merged.
    // Coincident nodes (multi-block interfaces, duplicates in a file) may share a key; distinct positions may not.
    void checkNodeKeysDistinct(const DeviceVector<KeyType>& keys,
                               const DeviceVector<RealType>& x,
                               const DeviceVector<RealType>& y,
                               const DeviceVector<RealType>& z) const
    {
        DeviceVector<KeyType> sorted(nodeCount_);
        DeviceVector<KeyType> order(nodeCount_);
        thrust::copy(thrust::device, keys.data(), keys.data() + nodeCount_, sorted.data());
        thrust::sequence(thrust::device, order.data(), order.data() + nodeCount_);
        thrust::sort_by_key(thrust::device, sorted.data(), sorted.data() + nodeCount_, order.data());

        const auto& box        = getBoundingBox();
        const RealType longest = std::max({box.xmax() - box.xmin(), box.ymax() - box.ymin(), box.zmax() - box.zmin()});
        const RealType apart   = RealType(1e-9) * longest;
        long collisions        = nodeCount_ < 2 ? 0
                                 : mars::transformReduce(
                                       thrust::counting_iterator<size_t>(1),
                                       thrust::counting_iterator<size_t>(nodeCount_),
                                       [k = sorted.data(), o = order.data(), px = x.data(), py = y.data(), pz = z.data(),
                                        apart] __device__(size_t i) -> long
                                       {
                                           if (k[i] != k[i - 1]) { return 0; }
                                           KeyType a = o[i], b = o[i - 1];
                                           return fabs(px[a] - px[b]) > apart || fabs(py[a] - py[b]) > apart ||
                                                  fabs(pz[a] - pz[b]) > apart;
                                       },
                                       0L, thrust::plus<long>());
        MPI_Allreduce(MPI_IN_PLACE, &collisions, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
        if (collisions > 0)
        {
            throw std::runtime_error("ElementDomain: " + std::to_string(collisions) +
                                     " distinct nodes share an SFC key; the key resolution " +
                                     std::to_string(longest / RealType(1ull << cstone::maxTreeLevel<KeyType>{})) +
                                     " is coarser than the node spacing (use 64-bit keys or a less elongated box)");
        }
    }

private:

    // Lazy initialization methods (called by public getters)
    void ensureSfcMap() const;
    void ensureAdjacency() const;
    void ensureHalo() const;
    void ensureNodeHaloTopo() const;
    void ensureCoordinateCache() const;
    void ensureSideSets() const;
    void loadSideSets();


    void syncImpl(DeviceVector<KeyType>& d_nodeSfcCodes,
                  const DeviceConnectivityTuple& d_conn_,
                  int blockSize,
                  int numBlocks)
    {
        if (elementCount_ == 0) return;
        if constexpr (std::is_same_v<ElementTag, TetTag>)
        {
            auto& d_i0 = std::get<0>(d_conn_);
            auto& d_i1 = std::get<1>(d_conn_);
            auto& d_i2 = std::get<2>(d_conn_);
            auto& d_i3 = std::get<3>(d_conn_);

            // Find representative nodes
            findRepresentativeNodesKernel<TetTag, KeyType, RealType><<<numBlocks, blockSize>>>(
                thrust::raw_pointer_cast(d_i0.data()), thrust::raw_pointer_cast(d_i1.data()),
                thrust::raw_pointer_cast(d_i2.data()), thrust::raw_pointer_cast(d_i3.data()), nullptr, nullptr, nullptr,
                nullptr, thrust::raw_pointer_cast(d_nodeSfcCodes.data()),
                thrust::raw_pointer_cast(d_elemToNodeMap_.data()), elementCount_);
            cudaCheckError();

            // Build SFC connectivity
            buildSfcConnectivity<TetTag, KeyType, RealType><<<numBlocks, blockSize>>>(
                thrust::raw_pointer_cast(d_i0.data()), thrust::raw_pointer_cast(d_i1.data()),
                thrust::raw_pointer_cast(d_i2.data()), thrust::raw_pointer_cast(d_i3.data()), nullptr, nullptr, nullptr,
                nullptr, thrust::raw_pointer_cast(d_nodeSfcCodes.data()),
                thrust::raw_pointer_cast(std::get<0>(d_conn_keys_).data()),
                thrust::raw_pointer_cast(std::get<1>(d_conn_keys_).data()),
                thrust::raw_pointer_cast(std::get<2>(d_conn_keys_).data()),
                thrust::raw_pointer_cast(std::get<3>(d_conn_keys_).data()), nullptr, nullptr, nullptr, nullptr,
                elementCount_);
            cudaCheckError();
        }
        else if constexpr (std::is_same_v<ElementTag, HexTag>)
        {
            auto& d_i0 = std::get<0>(d_conn_);
            auto& d_i1 = std::get<1>(d_conn_);
            auto& d_i2 = std::get<2>(d_conn_);
            auto& d_i3 = std::get<3>(d_conn_);
            auto& d_i4 = std::get<4>(d_conn_);
            auto& d_i5 = std::get<5>(d_conn_);
            auto& d_i6 = std::get<6>(d_conn_);
            auto& d_i7 = std::get<7>(d_conn_);

            // Find representative nodes
            findRepresentativeNodesKernel<HexTag, KeyType, RealType>
                <<<numBlocks, blockSize>>>(thrust::raw_pointer_cast(d_i0.data()), thrust::raw_pointer_cast(d_i1.data()),
                                           thrust::raw_pointer_cast(d_i2.data()), thrust::raw_pointer_cast(d_i3.data()),
                                           thrust::raw_pointer_cast(d_i4.data()), thrust::raw_pointer_cast(d_i5.data()),
                                           thrust::raw_pointer_cast(d_i6.data()), thrust::raw_pointer_cast(d_i7.data()),
                                           thrust::raw_pointer_cast(d_nodeSfcCodes.data()),
                                           thrust::raw_pointer_cast(d_elemToNodeMap_.data()), elementCount_);
            cudaCheckError();

            // Build SFC connectivity for hex
            buildSfcConnectivity<HexTag, KeyType, RealType>
                <<<numBlocks, blockSize>>>(thrust::raw_pointer_cast(d_i0.data()), thrust::raw_pointer_cast(d_i1.data()),
                                           thrust::raw_pointer_cast(d_i2.data()), thrust::raw_pointer_cast(d_i3.data()),
                                           thrust::raw_pointer_cast(d_i4.data()), thrust::raw_pointer_cast(d_i5.data()),
                                           thrust::raw_pointer_cast(d_i6.data()), thrust::raw_pointer_cast(d_i7.data()),
                                           thrust::raw_pointer_cast(d_nodeSfcCodes.data()),
                                           thrust::raw_pointer_cast(std::get<0>(d_conn_keys_).data()),
                                           thrust::raw_pointer_cast(std::get<1>(d_conn_keys_).data()),
                                           thrust::raw_pointer_cast(std::get<2>(d_conn_keys_).data()),
                                           thrust::raw_pointer_cast(std::get<3>(d_conn_keys_).data()),
                                           thrust::raw_pointer_cast(std::get<4>(d_conn_keys_).data()),
                                           thrust::raw_pointer_cast(std::get<5>(d_conn_keys_).data()),
                                           thrust::raw_pointer_cast(std::get<6>(d_conn_keys_).data()),
                                           thrust::raw_pointer_cast(std::get<7>(d_conn_keys_).data()), elementCount_);
            cudaCheckError();
        }
        else if constexpr (std::is_same_v<ElementTag, TriTag>)
        {
            auto& d_i0 = std::get<0>(d_conn_);
            auto& d_i1 = std::get<1>(d_conn_);
            auto& d_i2 = std::get<2>(d_conn_);

            // Find representative nodes for triangles
            findRepresentativeNodesKernel<TriTag, KeyType, RealType><<<numBlocks, blockSize>>>(
                thrust::raw_pointer_cast(d_i0.data()), thrust::raw_pointer_cast(d_i1.data()),
                thrust::raw_pointer_cast(d_i2.data()), nullptr, // This one stays nullptr since tri only has 3 nodes
                thrust::raw_pointer_cast(d_nodeSfcCodes.data()), thrust::raw_pointer_cast(d_elemToNodeMap_.data()),
                elementCount_);
            cudaCheckError();

            // Build SFC connectivity for triangles (would need 3-node version)
            // buildSfcConnectivity<TriTag, KeyType, RealType><<<...>>>(...);
        }
        else if constexpr (std::is_same_v<ElementTag, QuadTag>)
        {
            auto& d_i0 = std::get<0>(d_conn_);
            auto& d_i1 = std::get<1>(d_conn_);
            auto& d_i2 = std::get<2>(d_conn_);
            auto& d_i3 = std::get<3>(d_conn_);

            // Find representative nodes for quads
            findRepresentativeNodesKernel<QuadTag, KeyType, RealType>
                <<<numBlocks, blockSize>>>(thrust::raw_pointer_cast(d_i0.data()), thrust::raw_pointer_cast(d_i1.data()),
                                           thrust::raw_pointer_cast(d_i2.data()), thrust::raw_pointer_cast(d_i3.data()),
                                           thrust::raw_pointer_cast(d_nodeSfcCodes.data()),
                                           thrust::raw_pointer_cast(d_elemToNodeMap_.data()), elementCount_);
            cudaCheckError();

            // Build SFC connectivity for quads
            buildSfcConnectivity<QuadTag, KeyType, RealType>
                <<<numBlocks, blockSize>>>(thrust::raw_pointer_cast(d_i0.data()), thrust::raw_pointer_cast(d_i1.data()),
                                           thrust::raw_pointer_cast(d_i2.data()), thrust::raw_pointer_cast(d_i3.data()),
                                           thrust::raw_pointer_cast(d_nodeSfcCodes.data()),
                                           thrust::raw_pointer_cast(std::get<0>(d_conn_keys_).data()),
                                           thrust::raw_pointer_cast(std::get<1>(d_conn_keys_).data()),
                                           thrust::raw_pointer_cast(std::get<2>(d_conn_keys_).data()),
                                           thrust::raw_pointer_cast(std::get<3>(d_conn_keys_).data()), elementCount_);
            cudaCheckError();
        }
    }
};

template<typename RealType>
cstone::Box<RealType> computeGlobalBoundingBox(const std::string& meshDir)
{
    // Use the SAME extension logic as readMeshWithElementPartitioning to ensure consistency
    std::string ext;
    if constexpr (std::is_same_v<RealType, float>) { ext = "float32"; }
    else if constexpr (std::is_same_v<RealType, double>) { ext = "double"; }
    else { throw std::runtime_error("Unsupported RealType for coordinate reading"); }

    std::ifstream x_file(meshDir + "/x." + ext, std::ios::binary);
    std::ifstream y_file(meshDir + "/y." + ext, std::ios::binary);
    std::ifstream z_file(meshDir + "/z." + ext, std::ios::binary);

    if (!x_file || !y_file || !z_file)
    {
        throw std::runtime_error("Failed to open coordinate files for global bounding box computation: " + meshDir +
                                 " (looking for ." + ext + " files)");
    }

    // Get total node count
    x_file.seekg(0, std::ios::end);
    size_t fileSize = x_file.tellg();
    x_file.seekg(0, std::ios::beg);

    size_t totalNodes;
    if (ext == "float32") { totalNodes = fileSize / sizeof(float); }
    else { totalNodes = fileSize / sizeof(double); }

    // Read ALL data at once (like createBoundingBox approach)
    if (ext == "float32")
    {
        std::vector<float> x_data(totalNodes), y_data(totalNodes), z_data(totalNodes);

        x_file.read(reinterpret_cast<char*>(x_data.data()), totalNodes * sizeof(float));
        y_file.read(reinterpret_cast<char*>(y_data.data()), totalNodes * sizeof(float));
        z_file.read(reinterpret_cast<char*>(z_data.data()), totalNodes * sizeof(float));

        // Use STL algorithms (like createBoundingBox)
        auto [xmin_it, xmax_it] = std::minmax_element(x_data.begin(), x_data.end());
        auto [ymin_it, ymax_it] = std::minmax_element(y_data.begin(), y_data.end());
        auto [zmin_it, zmax_it] = std::minmax_element(z_data.begin(), z_data.end());

        // Convert to RealType if needed
        RealType xmin = static_cast<RealType>(*xmin_it);
        RealType xmax = static_cast<RealType>(*xmax_it);
        RealType ymin = static_cast<RealType>(*ymin_it);
        RealType ymax = static_cast<RealType>(*ymax_it);
        RealType zmin = static_cast<RealType>(*zmin_it);
        RealType zmax = static_cast<RealType>(*zmax_it);

        // Add padding
        RealType padding = 0.05;
        RealType xRange  = xmax - xmin;
        RealType yRange  = ymax - ymin;
        RealType zRange  = zmax - zmin;

        return cstone::Box<RealType>(xmin - padding * xRange, xmax + padding * xRange, ymin - padding * yRange,
                                     ymax + padding * yRange, zmin - padding * zRange, zmax + padding * zRange);
    }
    else
    {
        // Similar for double files
        std::vector<double> x_data(totalNodes), y_data(totalNodes), z_data(totalNodes);

        x_file.read(reinterpret_cast<char*>(x_data.data()), totalNodes * sizeof(double));
        y_file.read(reinterpret_cast<char*>(y_data.data()), totalNodes * sizeof(double));
        z_file.read(reinterpret_cast<char*>(z_data.data()), totalNodes * sizeof(double));

        auto [xmin_it, xmax_it] = std::minmax_element(x_data.begin(), x_data.end());
        auto [ymin_it, ymax_it] = std::minmax_element(y_data.begin(), y_data.end());
        auto [zmin_it, zmax_it] = std::minmax_element(z_data.begin(), z_data.end());

        RealType xmin = static_cast<RealType>(*xmin_it);
        RealType xmax = static_cast<RealType>(*xmax_it);
        RealType ymin = static_cast<RealType>(*ymin_it);
        RealType ymax = static_cast<RealType>(*ymax_it);
        RealType zmin = static_cast<RealType>(*zmin_it);
        RealType zmax = static_cast<RealType>(*zmax_it);

        RealType padding = 0.05;
        RealType xRange  = xmax - xmin;
        RealType yRange  = ymax - ymin;
        RealType zRange  = zmax - zmin;

        return cstone::Box<RealType>(xmin - padding * xRange, xmax + padding * xRange, ymin - padding * yRange,
                                     ymax + padding * yRange, zmin - padding * zRange, zmax + padding * zRange);
    }
}

// Warning: This would create a local bounding box if called on a part on local coords.
template<typename RealType, typename CoordTuple>
cstone::Box<RealType> createBoundingBox(const CoordTuple& coords, RealType padding = 0.05)
{
    std::cout << "WARNING: Creating LOCAL bounding box!" << std::endl;
    std::cout << "    This may cause coordinate displacement in multi-rank SFC applications!" << std::endl;
    std::cout << "    Consider using computeGlobalBoundingBox() instead." << std::endl;

    // Convert device vectors to host vectors first if needed
    std::vector<RealType> h_x, h_y, h_z;

    // Get the vectors either directly or convert from device to host
    if constexpr (std::is_same_v<std::decay_t<decltype(std::get<0>(coords))>, std::vector<RealType>>)
    {
        // Host vectors - direct reference
        const auto& x = std::get<0>(coords);
        const auto& y = std::get<1>(coords);
        const auto& z = std::get<2>(coords);

        // Find min/max coordinates
        auto minmax_x = std::minmax_element(x.begin(), x.end());
        auto minmax_y = std::minmax_element(y.begin(), y.end());
        auto minmax_z = std::minmax_element(z.begin(), z.end());

        // Create box with padding
        RealType x_min = *minmax_x.first - padding;
        RealType x_max = *minmax_x.second + padding;
        RealType y_min = *minmax_y.first - padding;
        RealType y_max = *minmax_y.second + padding;
        RealType z_min = *minmax_z.first - padding;
        RealType z_max = *minmax_z.second + padding;

        return cstone::Box<RealType>(x_min, x_max, y_min, y_max, z_min, z_max);
    }
    else
    {
        // Device vectors - convert to host
        h_x = toHost(std::get<0>(coords));
        h_y = toHost(std::get<1>(coords));
        h_z = toHost(std::get<2>(coords));

        // Find min/max coordinates on host vectors
        auto minmax_x = std::minmax_element(h_x.begin(), h_x.end());
        auto minmax_y = std::minmax_element(h_y.begin(), h_y.end());
        auto minmax_z = std::minmax_element(h_z.begin(), h_z.end());

        // Create box with padding
        RealType x_min = *minmax_x.first - padding;
        RealType x_max = *minmax_x.second + padding;
        RealType y_min = *minmax_y.first - padding;
        RealType y_max = *minmax_y.second + padding;
        RealType z_min = *minmax_z.first - padding;
        RealType z_max = *minmax_z.second + padding;

        return cstone::Box<RealType>(x_min, x_max, y_min, y_max, z_min, z_max);
    }
}

// Compute global bounding box from coordinate data (host vectors).
//
// periodicAxesMask (bit 0=X,1=Y,2=Z): for a periodic axis the box is the
// EXACT [periodicLo, periodicHi] extent with NO padding and the cstone
// boundary set to periodic -- cstone uses the box length as the wrap period,
// so a padded extent would make applyPbc wrap to the wrong position. Open
// axes keep the usual padded min/max. Default 0 -> fully open / padded,
// identical to the original behavior (cavity / channel / wing unaffected).
template<typename RealType>
cstone::Box<RealType> computeGlobalBoundingBoxFromCoords(const std::vector<RealType>& x_coords,
                                                         const std::vector<RealType>& y_coords,
                                                         const std::vector<RealType>& z_coords,
                                                         RealType padding = 0.05,
                                                         int periodicAxesMask = 0,
                                                         RealType periodicLo = RealType(0),
                                                         RealType periodicHi = RealType(0))
{
    if (x_coords.empty() || y_coords.empty() || z_coords.empty())
    {
        throw std::runtime_error("Cannot compute bounding box from empty coordinate data");
    }

    // Find LOCAL min/max coordinates
    auto [xmin_it, xmax_it] = std::minmax_element(x_coords.begin(), x_coords.end());
    auto [ymin_it, ymax_it] = std::minmax_element(y_coords.begin(), y_coords.end());
    auto [zmin_it, zmax_it] = std::minmax_element(z_coords.begin(), z_coords.end());

    RealType local_xmin = *xmin_it;
    RealType local_xmax = *xmax_it;
    RealType local_ymin = *ymin_it;
    RealType local_ymax = *ymax_it;
    RealType local_zmin = *zmin_it;
    RealType local_zmax = *zmax_it;

    // Compute GLOBAL min/max across all ranks using MPI
    RealType global_xmin, global_xmax, global_ymin, global_ymax, global_zmin, global_zmax;
    MPI_Allreduce(&local_xmin, &global_xmin, 1, std::is_same_v<RealType, float> ? MPI_FLOAT : MPI_DOUBLE, MPI_MIN,
                  MPI_COMM_WORLD);
    MPI_Allreduce(&local_xmax, &global_xmax, 1, std::is_same_v<RealType, float> ? MPI_FLOAT : MPI_DOUBLE, MPI_MAX,
                  MPI_COMM_WORLD);
    MPI_Allreduce(&local_ymin, &global_ymin, 1, std::is_same_v<RealType, float> ? MPI_FLOAT : MPI_DOUBLE, MPI_MIN,
                  MPI_COMM_WORLD);
    MPI_Allreduce(&local_ymax, &global_ymax, 1, std::is_same_v<RealType, float> ? MPI_FLOAT : MPI_DOUBLE, MPI_MAX,
                  MPI_COMM_WORLD);
    MPI_Allreduce(&local_zmin, &global_zmin, 1, std::is_same_v<RealType, float> ? MPI_FLOAT : MPI_DOUBLE, MPI_MIN,
                  MPI_COMM_WORLD);
    MPI_Allreduce(&local_zmax, &global_zmax, 1, std::is_same_v<RealType, float> ? MPI_FLOAT : MPI_DOUBLE, MPI_MAX,
                  MPI_COMM_WORLD);

    // Add padding based on GLOBAL ranges
    RealType xRange = global_xmax - global_xmin;
    RealType yRange = global_ymax - global_ymin;
    RealType zRange = global_zmax - global_zmin;

    using BT = cstone::BoundaryType;
    const bool px = (periodicAxesMask & 1) != 0;
    const bool py = (periodicAxesMask & 2) != 0;
    const bool pz = (periodicAxesMask & 4) != 0;

    // For periodic axes use the exact [periodicLo, periodicHi] extent with no
    // padding (cstone wraps modulo the box length); for open axes keep the
    // padded min/max.
    RealType xlo = px ? periodicLo : (global_xmin - padding * xRange);
    RealType xhi = px ? periodicHi : (global_xmax + padding * xRange);
    RealType ylo = py ? periodicLo : (global_ymin - padding * yRange);
    RealType yhi = py ? periodicHi : (global_ymax + padding * yRange);
    RealType zlo = pz ? periodicLo : (global_zmin - padding * zRange);
    RealType zhi = pz ? periodicHi : (global_zmax + padding * zRange);

    return cstone::Box<RealType>(xlo, xhi, ylo, yhi, zlo, zhi,
                                 px ? BT::periodic : BT::open,
                                 py ? BT::periodic : BT::open,
                                 pz ? BT::periodic : BT::open);
}

template<typename KeyType, typename RealType>
void testSfcPrecision(const cstone::Box<RealType>& box, int rank = 0)
{
#ifndef NDEBUG // Only run in debug builds (when NDEBUG is NOT defined)
    RealType domainSizeX   = box.xmax() - box.xmin();
    RealType domainSizeY   = box.ymax() - box.ymin();
    RealType domainSizeZ   = box.zmax() - box.zmin();
    RealType maxDomainSize = std::max({domainSizeX, domainSizeY, domainSizeZ});

    constexpr int totalBits  = sizeof(KeyType) * 8;
    constexpr int bitsPerDim = totalBits / 3;
    RealType sfcPrecision    = maxDomainSize / (1ULL << bitsPerDim);

    if (rank == 0)
    {
        std::cout << "=== SFC Precision Analysis (DEBUG) ===" << std::endl;
        std::cout << "KeyType: " << (sizeof(KeyType) == 4 ? "uint32_t" : "uint64_t") << " (" << totalBits << " bits)"
                  << std::endl;
        std::cout << "Domain size: [" << domainSizeX << " x " << domainSizeY << " x " << domainSizeZ << "]"
                  << std::endl;
        std::cout << "SFC precision: " << sfcPrecision << " units" << std::endl;

        if (sizeof(KeyType) == 4 && sfcPrecision > 0.001)
        {
            std::cout << "⚠️  WARNING: Consider using uint64_t KeyType!" << std::endl;
        }
        else { std::cout << "✅ SFC precision should be sufficient." << std::endl; }
        std::cout << "=======================================" << std::endl;
    }
#endif // !NDEBUG
}

// Log free/total GPU memory at every rank around the cstone sync. Lets us
// pinpoint which rank hit the OOM ceiling and how close the survivors got.
inline void logGpuMemAroundSync(int rank, const char* tag)
{
    size_t freeBytes = 0, totalBytes = 0;
    cudaError_t err = cudaMemGetInfo(&freeBytes, &totalBytes);
    if (err != cudaSuccess) return;
    double freeGiB  = static_cast<double>(freeBytes)  / (1024.0 * 1024.0 * 1024.0);
    double totalGiB = static_cast<double>(totalBytes) / (1024.0 * 1024.0 * 1024.0);
    std::cout << "[GPU mem r" << rank << " " << tag << "] free=" << freeGiB
              << " GiB / " << totalGiB << " GiB" << std::endl;
}

// Element domain constructor
template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>::ElementDomain(const std::string& meshFile,
                                                                            int rank,
                                                                            int numRanks,
                                                                            bool storeOriginalCoords,
                                                                            int bucketSize,
                                                                            unsigned bucketSizeFocus,
                                                                            int periodicAxesMask,
                                                                            RealType periodicBoxLo,
                                                                            RealType periodicBoxHi,
                                                                            bool storeSideSets,
                                                                            line_sfc::Mode points)
    : rank_(rank)
    , numRanks_(numRanks)
    , box_(0, 1)
    , points_(points)
    , storeOriginalCoords_(storeOriginalCoords)
    , storeSideSets_(storeSideSets)
    , meshFile_(meshFile)
{
    if (rank == 0) {
        std::cout << "ElementDomain: Using bucketSize=" << bucketSize
                  << ", bucketSizeFocus=" << bucketSizeFocus << " (passed as parameters)" << std::endl;
    }

    // Host data in SoA format
    HostCoordsTuple h_coords;     // (x, y, z)
    HostConnectivityTuple h_conn; // (i0, i1, i2, ...) depends on element type

    // Device data (will be filled by transferDataToGPU)
    DeviceConnectivityTuple d_conn_;
    DeviceCoordsTuple d_coords_;

    using clk = std::chrono::high_resolution_clock;
    auto t0 = clk::now();

    // Read the mesh in SoA format (host-side: disk + GPU dedup + remap)
    readMeshDataSoA(meshFile, h_coords, h_conn);
    auto t1 = clk::now();
    readMeshTimeMs = std::chrono::duration<float, std::milli>(t1 - t0).count();

    periodicAxesMask_ = periodicAxesMask;   // remember for AMR-resync box rebuilds
    // Periodic boxes keep the real vertex coordinates. Moving a max-face vertex
    // onto its min-face image would make the wrap-around element span the whole
    // box backwards and corrupt its Jacobian and area vectors. Only the cstone
    // Box is made periodic (below): its halo search then wraps around (applyPbc),
    // so each rank also receives the elements across every periodic face.
    // The periodic pairs are matched later by buildPeriodicMap
    // (fem/mars_periodic_bc.hpp), and DofSpace (fem/mars_dof_space.hpp) gives
    // each pair one DOF.
    if (periodicAxesMask != 0 && rank_ == 0) {
        std::cout << "Periodic box: axes mask=" << periodicAxesMask
                  << " (cstone Box set periodic; coords NOT shifted; DOF "
                  << "identity handled in setupNSStepper)." << std::endl;
    }

    RealType theta = 0.5;

    box_ = computeGlobalBoundingBoxFromCoords<RealType>(std::get<0>(h_coords), std::get<1>(h_coords),
                                                        std::get<2>(h_coords),
                                                        RealType(0.05),
                                                        periodicAxesMask,
                                                        periodicBoxLo, periodicBoxHi);
    auto t2 = clk::now();
    bboxTimeMs = std::chrono::duration<float, std::milli>(t2 - t1).count();

    if (std::getenv("MARS_VERBOSE_MESH"))
        std::cout << "Rank " << rank_ << ": Created bounding box: [" << box_.xmin() << "," << box_.xmax() << "] ["
                  << box_.ymin() << "," << box_.ymax() << "] [" << box_.zmin() << "," << box_.zmax() << "]" << std::endl;

    // Test SFC precision for this domain (debug only)
    testSfcPrecision<KeyType, RealType>(box_, rank_);

    domain_ = std::make_unique<DomainType>(defaultExecution<AcceleratorTag>(), rank, numRanks,
                                           globalTreeBucket(bucketSize, bucketSizeFocus),
                                           bucketSizeFocus, theta, MPI_COMM_WORLD, box_);
    configureHalos();

    // Transfer data to GPU before sync
    auto t3 = clk::now();
    transferDataToGPU(h_coords, h_conn, d_coords_, d_conn_);
    cudaCheckCall(cudaDeviceSynchronize());
    auto t4 = clk::now();
    h2dTimeMs = std::chrono::duration<float, std::milli>(t4 - t3).count();

    // Calculate characteristic sizes
    calculateCharacteristicSizes(d_conn_, d_coords_);
    cudaCheckCall(cudaDeviceSynchronize());
    auto t5 = clk::now();
    charSizeTimeMs = std::chrono::duration<float, std::milli>(t5 - t4).count();

    std::cout << "Rank " << rank_ << ": Before sync - bucketSize=" << bucketSize
              << ", bucketSizeFocus=" << bucketSizeFocus << ", theta=" << theta << std::endl;

    logGpuMemAroundSync(rank_, "pre-sync");
    sync(d_conn_, d_coords_);
    cudaCheckCall(cudaDeviceSynchronize());
    logGpuMemAroundSync(rank_, "post-sync");
    auto t6 = clk::now();
    syncTimeMs = std::chrono::duration<float, std::milli>(t6 - t5).count();

    loadSideSets();

    if (std::getenv("MARS_VERBOSE_MESH"))
        std::cout << "Rank " << rank_ << " initialized " << ElementTag::Name << " domain with " << nodeCount_
                  << " nodes and " << elementCount_ << " elements." << std::endl;
}

// Constructor from mesh data (for MFEM or other formats) - automatically computes bounding box
template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>::ElementDomain(const HostCoordsTuple& h_coords,
                                                                            const HostConnectivityTuple& h_conn,
                                                                            int rank,
                                                                            int numRanks,
                                                                            int bucketSize,
                                                                            bool storeOriginalCoords,
                                                                            unsigned bucketSizeFocus)
    : rank_(rank)
    , numRanks_(numRanks)
    , box_(0, 1)
    , storeOriginalCoords_(storeOriginalCoords)
{
    DeviceConnectivityTuple d_conn_;
    DeviceCoordsTuple d_coords_;

    // Set counts from input data
    nodeCount_    = std::get<0>(h_coords).size();
    elementCount_ = std::get<0>(h_conn).size();

    // Compute global bounding box from the provided coordinate data
    box_ = computeGlobalBoundingBoxFromCoords<RealType>(std::get<0>(h_coords), std::get<1>(h_coords),
                                                        std::get<2>(h_coords));

    RealType theta = 0.5;

    std::cout << "Rank " << rank_ << ": Computed bounding box from coordinates: [" << box_.xmin() << "," << box_.xmax()
              << "] [" << box_.ymin() << "," << box_.ymax() << "] [" << box_.zmin() << "," << box_.zmax() << "]"
              << std::endl;

    // Test SFC precision for this domain (debug only)
    testSfcPrecision<KeyType, RealType>(box_, rank_);

    domain_ = std::make_unique<DomainType>(defaultExecution<AcceleratorTag>(), rank, numRanks,
                                           globalTreeBucket(bucketSize, bucketSizeFocus),
                                           bucketSizeFocus, theta, MPI_COMM_WORLD, box_);
    configureHalos();

    // Transfer data to GPU before sync
    transferDataToGPU(h_coords, h_conn, d_coords_, d_conn_);

    // Calculate characteristic sizes
    calculateCharacteristicSizes(d_conn_, d_coords_);

    std::cout << "Rank " << rank_ << ": Before sync - bucketSize=" << bucketSize
              << ", bucketSizeFocus=" << bucketSizeFocus << ", theta=" << theta << ", input nodes=" << nodeCount_
              << ", input elements=" << elementCount_ << std::endl;

    logGpuMemAroundSync(rank_, "pre-sync");
    sync(d_conn_, d_coords_);
    logGpuMemAroundSync(rank_, "post-sync");

    if (std::getenv("MARS_VERBOSE_MESH"))
        std::cout << "Rank " << rank_ << " initialized " << ElementTag::Name << " domain with " << nodeCount_
                  << " nodes and " << elementCount_ << " elements." << std::endl;
}

// Constructor from mesh data with boundary info - automatically computes bounding box
template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>::ElementDomain(const HostCoordsTuple& h_coords,
                                                                            const HostConnectivityTuple& h_conn,
                                                                            const HostBoundaryTuple& h_boundary,
                                                                            int rank,
                                                                            int numRanks,
                                                                            int bucketSize,
                                                                            unsigned bucketSizeFocus)
    : rank_(rank)
    , numRanks_(numRanks)
    , box_(0, 1)
{
    DeviceConnectivityTuple d_conn_;
    DeviceCoordsTuple d_coords_;

    // Set counts from input data
    nodeCount_    = std::get<0>(h_coords).size();
    elementCount_ = std::get<0>(h_conn).size();

    // Compute global bounding box from the provided coordinate data
    box_ = computeGlobalBoundingBoxFromCoords<RealType>(std::get<0>(h_coords), std::get<1>(h_coords),
                                                        std::get<2>(h_coords));

    RealType theta = 0.5;

    std::cout << "Rank " << rank_ << ": Computed bounding box from coordinates: [" << box_.xmin() << "," << box_.xmax()
              << "] [" << box_.ymin() << "," << box_.ymax() << "] [" << box_.zmin() << "," << box_.zmax() << "]"
              << std::endl;

    // Test SFC precision for this domain (debug only)
    testSfcPrecision<KeyType, RealType>(box_, rank_);

    domain_ = std::make_unique<DomainType>(defaultExecution<AcceleratorTag>(), rank, numRanks,
                                           globalTreeBucket(bucketSize, bucketSizeFocus),
                                           bucketSizeFocus, theta, MPI_COMM_WORLD, box_);
    configureHalos();

    // Transfer data to GPU before sync (including boundary data)
    transferDataToGPU(h_coords, h_conn, h_boundary, d_coords_, d_conn_, d_boundary_);

    // Calculate characteristic sizes
    calculateCharacteristicSizes(d_conn_, d_coords_);

    std::cout << "Rank " << rank_ << ": Before sync - bucketSize=" << bucketSize
              << ", bucketSizeFocus=" << bucketSizeFocus << ", theta=" << theta << ", input nodes=" << nodeCount_
              << ", input elements=" << elementCount_ << std::endl;

    logGpuMemAroundSync(rank_, "pre-sync");
    sync(d_conn_, d_coords_);
    logGpuMemAroundSync(rank_, "post-sync");

    if (std::getenv("MARS_VERBOSE_MESH"))
        std::cout << "Rank " << rank_ << " initialized " << ElementTag::Name << " domain with " << nodeCount_
                  << " nodes and " << elementCount_ << " elements." << std::endl;
}

// Device-data constructor: no host round-trip
template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>::ElementDomain(DeviceCoordsTuple&& d_coords,
                                                                            DeviceConnectivityTuple&& d_conn,
                                                                            int rank,
                                                                            int numRanks,
                                                                            int bucketSize,
                                                                            unsigned bucketSizeFocus,
                                                                            const cstone::Box<RealType>* fixedBox,
                                                                            DeviceVector<KeyType>* generations)
    : rank_(rank)
    , numRanks_(numRanks)
    , box_(0, 1)
{
    if constexpr (!std::is_same_v<AcceleratorTag, cstone::execution::Gpu>)
    {
        throw std::runtime_error("ElementDomain device-data constructor requires the GPU execution policy");
    }

    auto& d_x = std::get<0>(d_coords);
    auto& d_y = std::get<1>(d_coords);
    auto& d_z = std::get<2>(d_coords);

    nodeCount_    = d_x.size();
    elementCount_ = std::get<0>(d_conn).size();

    if (fixedBox)
    {
        RealType lower[3], upper[3];
        device_mesh_extent(d_x.data(), d_y.data(), d_z.data(), nodeCount_, MPI_COMM_WORLD, lower, upper);
        const RealType lo[3] = {fixedBox->xmin(), fixedBox->ymin(), fixedBox->zmin()};
        const RealType hi[3] = {fixedBox->xmax(), fixedBox->ymax(), fixedBox->zmax()};
        for (int d = 0; d < 3; ++d)
            if (lower[d] < lo[d] || upper[d] > hi[d])
                throw std::runtime_error("ElementDomain: node coordinates lie outside the fixed box");
        box_ = *fixedBox;
    }
    else
        box_ = device_mesh_box(d_x.data(), d_y.data(), d_z.data(), nodeCount_, MPI_COMM_WORLD);

    RealType theta = 0.5;

    domain_ = std::make_unique<DomainType>(defaultExecution<AcceleratorTag>(), rank, numRanks,
                                           globalTreeBucket(bucketSize, bucketSizeFocus),
                                           bucketSizeFocus, theta, MPI_COMM_WORLD, box_);
    configureHalos();

    if (generations)
    {
        int invalid = generations->size() != elementCount_;
        MPI_Allreduce(MPI_IN_PLACE, &invalid, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
        if (invalid) throw std::runtime_error("AMR generation count differs from input connectivity");
        d_refinement_generations_       = std::move(*generations);
        refinement_generations_enabled_ = true;
    }

    // d_props_ is initialized in calculateCharacteristicSizes; no transferDataToGPU needed
    DeviceConnectivityTuple d_conn_local = std::move(d_conn);
    DeviceCoordsTuple       d_coords_local = std::move(d_coords);
    calculateCharacteristicSizes(d_conn_local, d_coords_local);

    logGpuMemAroundSync(rank_, "pre-sync");
    sync(d_conn_local, d_coords_local);
    logGpuMemAroundSync(rank_, "post-sync");

    std::cout << "Rank " << rank_ << " initialized " << ElementTag::Name << " domain (device ctor) with "
              << nodeCount_ << " nodes and " << elementCount_ << " elements." << std::endl;
}

// Read mesh data in SoA format; uses element-based partitioning for better data locality
template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
void ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>::readMeshDataSoA(const std::string& meshFile,
                                                                                   HostCoordsTuple& h_coords_,
                                                                                   HostConnectivityTuple& h_conn_)
{
    int rank = rank_;
    int numRanks = numRanks_;
    if (std::getenv("MARS_VERBOSE_MESH"))
        std::cout << "Reading mesh data from " << meshFile << " on rank " << rank << std::endl;
    try
    {
        // Helper to handle coordinate conversion based on type
        // Now uses RealType directly since mesh readers use RealType for precision
        auto processCoordinates =
            [&](std::vector<RealType>& x_data, std::vector<RealType>& y_data, std::vector<RealType>& z_data)
        {
            auto& h_x = std::get<0>(h_coords_);
            auto& h_y = std::get<1>(h_coords_);
            auto& h_z = std::get<2>(h_coords_);

            // Direct move since mesh readers now use RealType
            h_x = std::move(x_data);
            h_y = std::move(y_data);
            h_z = std::move(z_data);
        };

        // Detect mesh file format based on extension
        // - .mesh = MFEM format
        // - .exo  = Exodus II format (netCDF)
        // - directory = binary mesh format
        namespace fs      = std::filesystem;
        bool isMFEMFile   = !fs::is_directory(meshFile) && meshFile.find(".mesh") != std::string::npos;
        bool isExodusFile = !fs::is_directory(meshFile) &&
                            (meshFile.find(".exo") != std::string::npos ||
                             meshFile.find(".e") != std::string::npos);

        // Use compile-time branching to select element type
        if constexpr (std::is_same_v<ElementTag, TetTag>)
        {
            if (isExodusFile)
            {
                // Use Exodus mesh reader for tet elements
                auto [readNodeCount, readElementCount, x_data, y_data, z_data, conn_tuple, localToGlobal,
                      boundaryNodes] =
                    mars::readExodusMeshWithElementPartitioning<4, RealType, KeyType>(meshFile, rank, numRanks);

                nodeCount_    = readNodeCount;
                elementCount_ = readElementCount;
                processCoordinates(x_data, y_data, z_data);
                h_conn_ = std::move(conn_tuple);

                // Store the global node indices
                d_localToGlobalNodeMap_.resize(localToGlobal.size());
                thrust::copy(localToGlobal.begin(), localToGlobal.end(),
                             thrust::device_pointer_cast(d_localToGlobalNodeMap_.data()));
            }
            else if (isMFEMFile)
            {
                // Use MFEM mesh reader
                auto [readNodeCount, readElementCount, x_data, y_data, z_data, conn_tuple, localToGlobal,
                      boundaryNodes] =
                    mars::readMFEMMeshWithElementPartitioning<4, RealType, KeyType>(meshFile, rank, numRanks);

                nodeCount_    = readNodeCount;
                elementCount_ = readElementCount;
                processCoordinates(x_data, y_data, z_data);
                h_conn_ = std::move(conn_tuple);

                // Store the global node indices
                d_localToGlobalNodeMap_.resize(localToGlobal.size());
                thrust::copy(localToGlobal.begin(), localToGlobal.end(),
                             thrust::device_pointer_cast(d_localToGlobalNodeMap_.data()));
            }
            else
            {
                // Use binary mesh reader
                auto [readNodeCount, readElementCount, x_data, y_data, z_data, conn_tuple, localToGlobal] =
                    mars::readMeshWithElementPartitioning<4, RealType, KeyType>(meshFile, rank, numRanks);

                nodeCount_    = readNodeCount;
                elementCount_ = readElementCount;
                processCoordinates(x_data, y_data, z_data);
                h_conn_ = std::move(conn_tuple);

                // Store the global node indices
                d_localToGlobalNodeMap_.resize(localToGlobal.size());
                thrust::copy(localToGlobal.begin(), localToGlobal.end(),
                             thrust::device_pointer_cast(d_localToGlobalNodeMap_.data()));
            }
        }
        else if constexpr (std::is_same_v<ElementTag, HexTag>)
        {
            if (isExodusFile)
            {
                // Use Exodus mesh reader for hex elements
                auto [readNodeCount, readElementCount, x_data, y_data, z_data, conn_tuple, localToGlobal,
                      boundaryNodes] =
                    mars::readExodusMeshWithElementPartitioning<8, RealType, KeyType>(meshFile, rank, numRanks);

                nodeCount_    = readNodeCount;
                elementCount_ = readElementCount;
                processCoordinates(x_data, y_data, z_data);
                h_conn_ = std::move(conn_tuple);

                // Store the global node indices
                d_localToGlobalNodeMap_.resize(localToGlobal.size());
                thrust::copy(localToGlobal.begin(), localToGlobal.end(),
                             thrust::device_pointer_cast(d_localToGlobalNodeMap_.data()));
            }
            else if (isMFEMFile)
            {
                // Use MFEM mesh reader for hex elements
                auto [readNodeCount, readElementCount, x_data, y_data, z_data, conn_tuple, localToGlobal,
                      boundaryNodes] =
                    mars::readMFEMMeshWithElementPartitioning<8, RealType, KeyType>(meshFile, rank, numRanks);

                nodeCount_    = readNodeCount;
                elementCount_ = readElementCount;
                processCoordinates(x_data, y_data, z_data);
                h_conn_ = std::move(conn_tuple);

                // Store the global node indices
                d_localToGlobalNodeMap_.resize(localToGlobal.size());
                thrust::copy(localToGlobal.begin(), localToGlobal.end(),
                             thrust::device_pointer_cast(d_localToGlobalNodeMap_.data()));
            }
            else
            {
                // Use binary mesh reader
                auto [readNodeCount, readElementCount, x_data, y_data, z_data, conn_tuple, localToGlobal] =
                    mars::readMeshWithElementPartitioning<8, RealType, KeyType>(meshFile, rank, numRanks);

                nodeCount_    = readNodeCount;
                elementCount_ = readElementCount;
                processCoordinates(x_data, y_data, z_data);
                h_conn_ = std::move(conn_tuple);

                // Store the global node indices
                d_localToGlobalNodeMap_.resize(localToGlobal.size());
                thrust::copy(localToGlobal.begin(), localToGlobal.end(),
                             thrust::device_pointer_cast(d_localToGlobalNodeMap_.data()));
            }
        }
        else if constexpr (std::is_same_v<ElementTag, TriTag>)
        {
            if (isMFEMFile)
            {
                // Use MFEM mesh reader for triangle elements
                // NOTE: Use RealType for coordinate precision (not float) to preserve exact values
                auto [readNodeCount, readElementCount, x_data, y_data, z_data, conn_tuple, localToGlobal,
                      boundaryNodes] =
                    mars::readMFEMMeshWithElementPartitioning<3, RealType, KeyType>(meshFile, rank, numRanks);

                nodeCount_    = readNodeCount;
                elementCount_ = readElementCount;
                processCoordinates(x_data, y_data, z_data);
                h_conn_ = std::move(conn_tuple);

                // Store the global node indices
                d_localToGlobalNodeMap_.resize(localToGlobal.size());
                thrust::copy(localToGlobal.begin(), localToGlobal.end(),
                             thrust::device_pointer_cast(d_localToGlobalNodeMap_.data()));
            }
            else
            {
                // Use binary mesh reader
                // NOTE: Use RealType for coordinate precision (not float) to preserve exact values
                auto [readNodeCount, readElementCount, x_data, y_data, z_data, conn_tuple, localToGlobal] =
                    mars::readMeshWithElementPartitioning<3, RealType, KeyType>(meshFile, rank, numRanks);

                nodeCount_    = readNodeCount;
                elementCount_ = readElementCount;
                processCoordinates(x_data, y_data, z_data);
                h_conn_ = std::move(conn_tuple);

                // Store the global node indices
                d_localToGlobalNodeMap_.resize(localToGlobal.size());
                thrust::copy(localToGlobal.begin(), localToGlobal.end(),
                             thrust::device_pointer_cast(d_localToGlobalNodeMap_.data()));
            }
        }
        else if constexpr (std::is_same_v<ElementTag, QuadTag>)
        {
            if (isMFEMFile)
            {
                // Use MFEM mesh reader for quad elements
                // NOTE: Use RealType for coordinate precision (not float) to preserve exact values
                auto [readNodeCount, readElementCount, x_data, y_data, z_data, conn_tuple, localToGlobal,
                      boundaryNodes] =
                    mars::readMFEMMeshWithElementPartitioning<4, RealType, KeyType>(meshFile, rank, numRanks);

                nodeCount_    = readNodeCount;
                elementCount_ = readElementCount;
                processCoordinates(x_data, y_data, z_data);
                h_conn_ = std::move(conn_tuple);

                // Store the global node indices
                d_localToGlobalNodeMap_.resize(localToGlobal.size());
                thrust::copy(localToGlobal.begin(), localToGlobal.end(),
                             thrust::device_pointer_cast(d_localToGlobalNodeMap_.data()));
            }
            else
            {
                // Use binary mesh reader
                // NOTE: Use RealType for coordinate precision (not float) to preserve exact values
                auto [readNodeCount, readElementCount, x_data, y_data, z_data, conn_tuple, localToGlobal] =
                    mars::readMeshWithElementPartitioning<4, RealType, KeyType>(meshFile, rank, numRanks);

                nodeCount_    = readNodeCount;
                elementCount_ = readElementCount;
                processCoordinates(x_data, y_data, z_data);
                h_conn_ = std::move(conn_tuple);

                // Store the global node indices
                d_localToGlobalNodeMap_.resize(localToGlobal.size());
                thrust::copy(localToGlobal.begin(), localToGlobal.end(),
                             thrust::device_pointer_cast(d_localToGlobalNodeMap_.data()));
            }
        }
        else
        {
            constexpr bool dependent_false = sizeof(ElementTag) != sizeof(ElementTag);
            static_assert(dependent_false, "Unsupported element type in readMeshDataSoA");
        }

        // Element-block-at-load for block-aware node identity (non-conformal / FSI). Read the
        // per-element block id. This runs before sync(), so numBlocks_ is set in time for the post-sync
        // createLocalToGlobalSfcMap branch, and d_elemBlock_ (pre-sync order, aligned with the
        // connectivity columns) is co-moved in sync().
        // Only Tet/Hex have an Exodus main-reader path; Tri/Quad go MFEM/binary. isExodusFile is a
        // loose substring match (".e"), so gate the Exodus block-read by element type to match the
        // main reader exactly and never route a Tri/Quad mesh into the netCDF reader.
        constexpr bool exodusCapable = std::is_same_v<ElementTag, TetTag> || std::is_same_v<ElementTag, HexTag>;
        if (blockNodeIdentityEnabled())
        {
            if (isExodusFile && exodusCapable)
            {
                auto [elemBlock, nBlocks] = mars::readExodusElementBlocks(meshFile, rank, numRanks);
                numBlocks_ = static_cast<int>(nBlocks);
                if (numBlocks_ > 1)
                {
                    d_elemBlock_.resize(elemBlock.size());
                    thrust::copy(elemBlock.begin(), elemBlock.end(),
                                 thrust::device_pointer_cast(d_elemBlock_.data()));
                }
            }
            else if (!isMFEMFile && !isExodusFile)  // binary directory mesh
            {
                auto [elemBlock, nBlocks] = mars::readBinaryElementBlocks(meshFile, rank, numRanks);
                numBlocks_ = static_cast<int>(nBlocks);
                if (numBlocks_ > 1)
                {
                    d_elemBlock_.resize(elemBlock.size());
                    thrust::copy(elemBlock.begin(), elemBlock.end(),
                                 thrust::device_pointer_cast(d_elemBlock_.data()));
                }
            }
            // MFEM (single block) or a non-Exodus-capable tag on an ".e" path -> numBlocks_ stays 1.
            if (rank == 0 && numBlocks_ > 1 && std::getenv("MARS_VERBOSE_MESH"))
                std::cout << "Block-aware node identity: " << numBlocks_ << " element blocks" << std::endl;
        }
    }
    catch (const std::exception& e)
    {
        std::cerr << "Error reading mesh from " << meshFile << ": " << e.what() << std::endl;
        if (numRanks > 1) MPI_Abort(MPI_COMM_WORLD, 1);
        throw;
    }
}

// Calculate characteristic sizes for elements - GPU-only version
template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
void ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>::calculateCharacteristicSizes(
    const DeviceConnectivityTuple& d_conn_, const DeviceCoordsTuple& d_coords_)
{
    // Work directly with device data
    auto& d_h = std::get<0>(d_props_);
    d_h.resize(nodeCount_);
    if (elementCount_ == 0)
    {
        thrust::fill(thrust::device, d_h.begin(), d_h.end(), RealType(0));
        return;
    }

    // Compute per-element h from actual edge lengths for Tet and Hex elements.
    // Cornerstone uses h as an SPH smoothing length (interaction radius = 2*h),
    // so h should reflect the local mesh size to avoid over-fetching ghost elements.
    if constexpr (std::is_same_v<AcceleratorTag, cstone::execution::Gpu> &&
                  (std::is_same_v<ElementTag, TetTag> || std::is_same_v<ElementTag, HexTag>))
    {
        DeviceVector<int> d_nodeTetCount(nodeCount_, 0);

        auto& d_x  = std::get<0>(d_coords_);
        auto& d_y  = std::get<1>(d_coords_);
        auto& d_z  = std::get<2>(d_coords_);
        auto& d_i0 = std::get<0>(d_conn_);
        auto& d_i1 = std::get<1>(d_conn_);
        auto& d_i2 = std::get<2>(d_conn_);
        auto& d_i3 = std::get<3>(d_conn_);

        constexpr int NodesPerElem = ElementTag::NodesPerElement;

        const KeyType* d_i4_ptr;
        const KeyType* d_i5_ptr;
        const KeyType* d_i6_ptr;
        const KeyType* d_i7_ptr;

        if constexpr (NodesPerElem > 4) { d_i4_ptr = thrust::raw_pointer_cast(std::get<4>(d_conn_).data()); }
        else { d_i4_ptr = nullptr; }

        if constexpr (NodesPerElem > 5) { d_i5_ptr = thrust::raw_pointer_cast(std::get<5>(d_conn_).data()); }
        else { d_i5_ptr = nullptr; }

        if constexpr (NodesPerElem > 6) { d_i6_ptr = thrust::raw_pointer_cast(std::get<6>(d_conn_).data()); }
        else { d_i6_ptr = nullptr; }

        if constexpr (NodesPerElem > 7) { d_i7_ptr = thrust::raw_pointer_cast(std::get<7>(d_conn_).data()); }
        else { d_i7_ptr = nullptr; }

        // accumulate edge lengths per node. The kernel atomically adds into d_h, and cstone's
        // DeviceVector does not initialize on resize, so zero it on every call (AMR re-syncs reuse it).
        thrust::fill(thrust::device, thrust::device_pointer_cast(d_h.data()),
                     thrust::device_pointer_cast(d_h.data() + nodeCount_), RealType(0));
        int blockSize = 256;
        int numBlocks = (elementCount_ + blockSize - 1) / blockSize;

        computeCharacteristicSizesKernel<ElementTag, KeyType, RealType><<<numBlocks, blockSize>>>(
            thrust::raw_pointer_cast(d_x.data()), thrust::raw_pointer_cast(d_y.data()),
            thrust::raw_pointer_cast(d_z.data()), thrust::raw_pointer_cast(d_i0.data()),
            thrust::raw_pointer_cast(d_i1.data()), thrust::raw_pointer_cast(d_i2.data()),
            thrust::raw_pointer_cast(d_i3.data()), d_i4_ptr, d_i5_ptr, d_i6_ptr, d_i7_ptr,
            thrust::raw_pointer_cast(d_nodeTetCount.data()), thrust::raw_pointer_cast(d_h.data()), elementCount_);

        cudaCheckError();

        // normalize by number of contributions
        numBlocks = (nodeCount_ + blockSize - 1) / blockSize;
        finalizeCharacteristicSizesKernel<KeyType, RealType><<<numBlocks, blockSize>>>(
            thrust::raw_pointer_cast(d_h.data()), thrust::raw_pointer_cast(d_nodeTetCount.data()), nodeCount_);

        cudaCheckError();
        // No clamp: h is a physical length and sets the cstone halo reach, so any absolute bound
        // would make halo coverage depend on the mesh's coordinate units.
    }
    else
    {
        // Fallback for Tri/Quad elements or CPU path: estimate h from mesh density.
        // Use cbrt(volume/count) as characteristic element size; factor 0.5 so 2h ~ element size.
        RealType domainVolume = (domain_->box().xmax() - domain_->box().xmin()) *
                                (domain_->box().ymax() - domain_->box().ymin()) *
                                (domain_->box().zmax() - domain_->box().zmin());
        RealType defaultH = RealType(0.5) * std::cbrt(domainVolume / static_cast<RealType>(elementCount_));

        int blockSize = 256;
        int numBlocks = (nodeCount_ + blockSize - 1) / blockSize;
        fillCharacteristicSizesKernel<RealType>
            <<<numBlocks, blockSize>>>(thrust::raw_pointer_cast(d_h.data()), nodeCount_, defaultH);
        cudaCheckError();
    }
}

template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
void ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>::sync(const DeviceConnectivityTuple& d_conn_,
                                                                        const DeviceCoordsTuple& d_coords_)
{
    if constexpr (std::is_same_v<AcceleratorTag, cstone::execution::Gpu>)
    {
        // Extract coordinates for clarity
        auto& d_x = std::get<0>(d_coords_);
        auto& d_y = std::get<1>(d_coords_);
        auto& d_z = std::get<2>(d_coords_);
        auto& d_h = std::get<0>(d_props_);

        // Calculate SFC codes for nodes
        DeviceVector<KeyType> d_nodeSfcCodes(nodeCount_);
        generateSfcKeys<KeyType, RealType>(thrust::raw_pointer_cast(d_x.data()), thrust::raw_pointer_cast(d_y.data()),
                                           thrust::raw_pointer_cast(d_z.data()),
                                           thrust::raw_pointer_cast(d_nodeSfcCodes.data()), nodeCount_,
                                           getBoundingBox());
        checkNodeKeysDistinct(d_nodeSfcCodes, d_x, d_y, d_z);

        // Find representative nodes for each element
        d_elemToNodeMap_.resize(elementCount_);

        // initialize connectivity keys storage
        initializeConnectivityKeys();

        int blockSize = 256;
        int numBlocks = (elementCount_ + blockSize - 1) / blockSize;

        // Call element-specific implementation
        syncImpl(d_nodeSfcCodes, d_conn_, blockSize, numBlocks);

        // Create element arrays
        DeviceVector<RealType> d_elemX(elementCount_);
        DeviceVector<RealType> d_elemY(elementCount_);
        DeviceVector<RealType> d_elemZ(elementCount_);
        DeviceVector<RealType> d_elemH(elementCount_);
        d_elemSfcCodes_.resize(elementCount_);
        // Cornerstone preserves removal markers; fresh mesh elements must not inherit them from reused memory.
        thrust::fill(thrust::device, thrust::device_pointer_cast(d_elemSfcCodes_.data()),
                     thrust::device_pointer_cast(d_elemSfcCodes_.data() + elementCount_), KeyType(0));

        // Extract element coordinates
        if (elementCount_)
            extractRepCoordinatesKernel<ElementTag, KeyType, RealType><<<numBlocks, blockSize>>>(
                thrust::raw_pointer_cast(d_x.data()), thrust::raw_pointer_cast(d_y.data()),
                thrust::raw_pointer_cast(d_z.data()), thrust::raw_pointer_cast(d_h.data()),
                thrust::raw_pointer_cast(d_elemToNodeMap_.data()), thrust::raw_pointer_cast(d_elemX.data()),
                thrust::raw_pointer_cast(d_elemY.data()), thrust::raw_pointer_cast(d_elemZ.data()),
                thrust::raw_pointer_cast(d_elemH.data()), elementCount_);
        cudaCheckError();

        // Only the input positions for Cornerstone change. Keep physical vertex keys and coordinates.
        if (points_ != line_sfc::Mode::corner)
        {
            if constexpr (std::is_same_v<ElementTag, HexTag> && std::is_same_v<RealType, double> &&
                          std::is_same_v<KeyType, uint64_t>)
            {
                amr::require_collectively(sfcOwnership_ && storeOriginalCoords_ && periodicAxesMask_ == 0 &&
                                          !storeSideSets_ && elementCount_ > 0,
                                          "SFC representatives require nonempty open hex slices", MPI_COMM_WORLD);
                auto conn = connPtrsOf<KeyType, 8>(d_conn_, std::make_index_sequence<8>{});
                bool remap = points_ == line_sfc::Mode::density || points_ == line_sfc::Mode::line;
                if (remap) d_line_metric_.resize(3 * line_sfc::stride);
                line_sfc::representatives(points_, conn, d_x.data(), d_y.data(), d_z.data(), elementCount_,
                                          d_elemX.data(), d_elemY.data(), d_elemZ.data(),
                                          remap ? d_line_metric_.data() : nullptr);
            }
            else MPI_Abort(MPI_COMM_WORLD, 5);
        }

        // With SFC node ownership the star completion adds every element an owner needs, so the distance search
        // only has to find direct neighbours. Search with each element's shortest edge: the mean edge length at
        // the representative node reaches many cells deep across flat or stretched cells.
        if (sfcOwnership_ && elementCount_)
        {
            auto conn = connPtrsOf<KeyType, NodesPerElement>(d_conn_, std::make_index_sequence<NodesPerElement>{});
            shortestEdgeLengths<ElementTag>(conn, thrust::raw_pointer_cast(d_x.data()),
                                            thrust::raw_pointer_cast(d_y.data()), thrust::raw_pointer_cast(d_z.data()),
                                            thrust::raw_pointer_cast(d_elemH.data()), elementCount_);
            cudaCheckError();
        }

        if (std::getenv("MARS_VERBOSE_MESH"))
            std::cout << "Rank " << rank_ << " syncing " << ElementTag::Name << " domain with " << elementCount_
                      << " elements." << std::endl;

        // SFC node ownership: between the cornerstone sync and the property halo exchange, add the elements
        // whose corners this rank owns as halos (see configureHalos)
        StarHaloKeysFn<KeyType> starHaloKeys;
        if (sfcOwnership_)
        {
            starHaloKeys = [this](DeviceVector<KeyType>& haloKeys)
            {
                updateSfcOwner();
                return requestStarHalos(*this, haloKeys);
            };
        }

        // Block-aware element sync. For multi-block meshes (non-conformal / FSI) co-move the per-
        // element block id (widened int -> KeyType) through cstone's SFC sort + cross-rank
        // redistribution + halo exchange, then narrow it back to the post-sync layout. Single-block
        // meshes take the unchanged syncDomainImpl. Used by the standard hex and tet/tri/quad paths.
        auto syncElem = [&]()
        {
            if (refinement_generations_enabled_)
            {
                if (numBlocks_ != 1) throw std::runtime_error("AMR generations require a single-block mesh");
                // The existing extra-property sync carries generations through sorting, redistribution and halos.
                syncDomainImplBlock(domain_.get(), d_elemSfcCodes_, d_elemX, d_elemY, d_elemZ, d_elemH, elementCount_,
                                    d_conn_keys_, d_refinement_generations_, starHaloKeys);
            }
            else if (numBlocks_ > 1)
            {
                DeviceVector<KeyType> d_elemBlockKeys(elementCount_);
                thrust::copy(thrust::device_pointer_cast(d_elemBlock_.data()),
                             thrust::device_pointer_cast(d_elemBlock_.data() + elementCount_),
                             thrust::device_pointer_cast(d_elemBlockKeys.data()));
                syncDomainImplBlock(domain_.get(), d_elemSfcCodes_, d_elemX, d_elemY, d_elemZ, d_elemH,
                                    elementCount_, d_conn_keys_, d_elemBlockKeys, starHaloKeys);
                d_elemBlock_.resize(elementCount_);  // elementCount_ is now post-sync (incl. halos)
                thrust::copy(thrust::device_pointer_cast(d_elemBlockKeys.data()),
                             thrust::device_pointer_cast(d_elemBlockKeys.data() + elementCount_),
                             thrust::device_pointer_cast(d_elemBlock_.data()));
            }
            else
            {
                syncDomainImpl(domain_.get(), d_elemSfcCodes_, d_elemX, d_elemY, d_elemZ, d_elemH,
                               elementCount_, d_conn_keys_, starHaloKeys);
            }
        };

        // Check if we need to sync with original coordinates (compile-time check for hex8)
        if constexpr (std::is_same_v<ElementTag, HexTag>) {
            if (storeOriginalCoords_) {
                // Extract original coordinates for all 8 nodes of each element (24 arrays total)
                DeviceVector<RealType> d_elemOrigX0(elementCount_), d_elemOrigY0(elementCount_), d_elemOrigZ0(elementCount_);
                DeviceVector<RealType> d_elemOrigX1(elementCount_), d_elemOrigY1(elementCount_), d_elemOrigZ1(elementCount_);
                DeviceVector<RealType> d_elemOrigX2(elementCount_), d_elemOrigY2(elementCount_), d_elemOrigZ2(elementCount_);
                DeviceVector<RealType> d_elemOrigX3(elementCount_), d_elemOrigY3(elementCount_), d_elemOrigZ3(elementCount_);
                DeviceVector<RealType> d_elemOrigX4(elementCount_), d_elemOrigY4(elementCount_), d_elemOrigZ4(elementCount_);
                DeviceVector<RealType> d_elemOrigX5(elementCount_), d_elemOrigY5(elementCount_), d_elemOrigZ5(elementCount_);
                DeviceVector<RealType> d_elemOrigX6(elementCount_), d_elemOrigY6(elementCount_), d_elemOrigZ6(elementCount_);
                DeviceVector<RealType> d_elemOrigX7(elementCount_), d_elemOrigY7(elementCount_), d_elemOrigZ7(elementCount_);

                // Extract original coordinates from input arrays
                auto& d_i0 = std::get<0>(d_conn_);
                auto& d_i1 = std::get<1>(d_conn_);
                auto& d_i2 = std::get<2>(d_conn_);
                auto& d_i3 = std::get<3>(d_conn_);
                auto& d_i4 = std::get<4>(d_conn_);
                auto& d_i5 = std::get<5>(d_conn_);
                auto& d_i6 = std::get<6>(d_conn_);
                auto& d_i7 = std::get<7>(d_conn_);


            if (elementCount_)
                extractElementNodeCoordsKernel<ElementTag, KeyType, RealType><<<numBlocks, blockSize>>>(
                    thrust::raw_pointer_cast(d_x.data()), thrust::raw_pointer_cast(d_y.data()), thrust::raw_pointer_cast(d_z.data()),
                    thrust::raw_pointer_cast(d_i0.data()), thrust::raw_pointer_cast(d_i1.data()),
                    thrust::raw_pointer_cast(d_i2.data()), thrust::raw_pointer_cast(d_i3.data()),
                    thrust::raw_pointer_cast(d_i4.data()), thrust::raw_pointer_cast(d_i5.data()),
                    thrust::raw_pointer_cast(d_i6.data()), thrust::raw_pointer_cast(d_i7.data()),
                    thrust::raw_pointer_cast(d_elemOrigX0.data()), thrust::raw_pointer_cast(d_elemOrigY0.data()), thrust::raw_pointer_cast(d_elemOrigZ0.data()),
                    thrust::raw_pointer_cast(d_elemOrigX1.data()), thrust::raw_pointer_cast(d_elemOrigY1.data()), thrust::raw_pointer_cast(d_elemOrigZ1.data()),
                    thrust::raw_pointer_cast(d_elemOrigX2.data()), thrust::raw_pointer_cast(d_elemOrigY2.data()), thrust::raw_pointer_cast(d_elemOrigZ2.data()),
                    thrust::raw_pointer_cast(d_elemOrigX3.data()), thrust::raw_pointer_cast(d_elemOrigY3.data()), thrust::raw_pointer_cast(d_elemOrigZ3.data()),
                    thrust::raw_pointer_cast(d_elemOrigX4.data()), thrust::raw_pointer_cast(d_elemOrigY4.data()), thrust::raw_pointer_cast(d_elemOrigZ4.data()),
                    thrust::raw_pointer_cast(d_elemOrigX5.data()), thrust::raw_pointer_cast(d_elemOrigY5.data()), thrust::raw_pointer_cast(d_elemOrigZ5.data()),
                    thrust::raw_pointer_cast(d_elemOrigX6.data()), thrust::raw_pointer_cast(d_elemOrigY6.data()), thrust::raw_pointer_cast(d_elemOrigZ6.data()),
                    thrust::raw_pointer_cast(d_elemOrigX7.data()), thrust::raw_pointer_cast(d_elemOrigY7.data()), thrust::raw_pointer_cast(d_elemOrigZ7.data()),
                    elementCount_);
            cudaCheckError();

            // Package into tuple for sync (direct tie, not std::ref)
            auto d_orig_coords = std::tie(
                d_elemOrigX0, d_elemOrigY0, d_elemOrigZ0,
                d_elemOrigX1, d_elemOrigY1, d_elemOrigZ1,
                d_elemOrigX2, d_elemOrigY2, d_elemOrigZ2,
                d_elemOrigX3, d_elemOrigY3, d_elemOrigZ3,
                d_elemOrigX4, d_elemOrigY4, d_elemOrigZ4,
                d_elemOrigX5, d_elemOrigY5, d_elemOrigZ5,
                d_elemOrigX6, d_elemOrigY6, d_elemOrigZ6,
                d_elemOrigX7, d_elemOrigY7, d_elemOrigZ7
            );

            // Sync with original coordinates. Multi-block co-move is not wired through this 24-
            // property path yet (tet FSI meshes use the standard path; hex interface meshes can run
            // with storeOriginalCoords_ off). Guard so a multi-block hex+origcoords mesh fails loudly
            // rather than silently dropping the block.
            if (numBlocks_ > 1)
                throw std::runtime_error("Multi-block (non-conformal/FSI) meshes with stored original "
                                         "coordinates are not supported yet; disable storeOriginalCoords "
                                         "or use a tet mesh.");
            syncDomainImplWithOrigCoords(domain_.get(), d_elemSfcCodes_, d_elemX, d_elemY, d_elemZ, d_elemH,
                                        elementCount_, d_conn_keys_, d_orig_coords, starHaloKeys);

            // Build adjacency to get local IDs (d_conn_keys_ -> d_conn_local_ids_)
            // This is needed because d_conn_keys_ contains SFC keys, not local node indices
            // IMPORTANT: Must call BEFORE allocating originalCoords_ because ensureAdjacency()
            // updates nodeCount_ via createLocalToGlobalSfcMap()
            ensureAdjacency();

            // Allocate node coordinate arrays using updated nodeCount_ (after ensureAdjacency)
            originalCoords_ = std::make_unique<OriginalCoordinates<ElementTag, RealType, KeyType, AcceleratorTag>>(nodeCount_);

            // Rebuild node arrays using post-sync LOCAL connectivity (d_conn_local_ids_)
            int newNumBlocks = (elementCount_ + blockSize - 1) / blockSize;
            if (elementCount_)
                rebuildNodeCoordsFromElementsKernel<ElementTag, KeyType, RealType><<<newNumBlocks, blockSize>>>(
                    thrust::raw_pointer_cast(std::get<0>(adjacency_->d_conn_local_ids_).data()),
                    thrust::raw_pointer_cast(std::get<1>(adjacency_->d_conn_local_ids_).data()),
                    thrust::raw_pointer_cast(std::get<2>(adjacency_->d_conn_local_ids_).data()),
                    thrust::raw_pointer_cast(std::get<3>(adjacency_->d_conn_local_ids_).data()),
                    thrust::raw_pointer_cast(std::get<4>(adjacency_->d_conn_local_ids_).data()),
                    thrust::raw_pointer_cast(std::get<5>(adjacency_->d_conn_local_ids_).data()),
                    thrust::raw_pointer_cast(std::get<6>(adjacency_->d_conn_local_ids_).data()),
                    thrust::raw_pointer_cast(std::get<7>(adjacency_->d_conn_local_ids_).data()),
                    thrust::raw_pointer_cast(d_elemOrigX0.data()), thrust::raw_pointer_cast(d_elemOrigY0.data()), thrust::raw_pointer_cast(d_elemOrigZ0.data()),
                    thrust::raw_pointer_cast(d_elemOrigX1.data()), thrust::raw_pointer_cast(d_elemOrigY1.data()), thrust::raw_pointer_cast(d_elemOrigZ1.data()),
                    thrust::raw_pointer_cast(d_elemOrigX2.data()), thrust::raw_pointer_cast(d_elemOrigY2.data()), thrust::raw_pointer_cast(d_elemOrigZ2.data()),
                    thrust::raw_pointer_cast(d_elemOrigX3.data()), thrust::raw_pointer_cast(d_elemOrigY3.data()), thrust::raw_pointer_cast(d_elemOrigZ3.data()),
                    thrust::raw_pointer_cast(d_elemOrigX4.data()), thrust::raw_pointer_cast(d_elemOrigY4.data()), thrust::raw_pointer_cast(d_elemOrigZ4.data()),
                    thrust::raw_pointer_cast(d_elemOrigX5.data()), thrust::raw_pointer_cast(d_elemOrigY5.data()), thrust::raw_pointer_cast(d_elemOrigZ5.data()),
                    thrust::raw_pointer_cast(d_elemOrigX6.data()), thrust::raw_pointer_cast(d_elemOrigY6.data()), thrust::raw_pointer_cast(d_elemOrigZ6.data()),
                    thrust::raw_pointer_cast(d_elemOrigX7.data()), thrust::raw_pointer_cast(d_elemOrigY7.data()), thrust::raw_pointer_cast(d_elemOrigZ7.data()),
                    thrust::raw_pointer_cast(originalCoords_->d_node_x_.data()),
                    thrust::raw_pointer_cast(originalCoords_->d_node_y_.data()),
                    thrust::raw_pointer_cast(originalCoords_->d_node_z_.data()),
                    elementCount_);
            cudaCheckError();
            } else {
                // Standard sync with SFC-decoded coordinates (block-aware for multi-block meshes)
                syncElem();
            }
        } else {
            syncElem();
            if constexpr (std::is_same_v<ElementTag, TetTag>)
                if (storeOriginalCoords_)
                {
                    amr::require_collectively(numBlocks_ == 1 && (numRanks_ == 1 || sfcOwnership_),
                        "Stored tet coordinates require single-block SFC ownership", MPI_COMM_WORLD);
                    const auto& keys = getLocalToGlobalSfcMap();
                    const auto& owned = getNodeOwnershipMap();
                    auto owner = sfcNodeOwner();
                    amr::AmrFieldMigration<amr::LeppDeviceExecution, KeyType, RealType> geometry(
                        d_nodeSfcCodes.data(), d_nodeSfcCodes.size(), nullptr, keys.data(), owned.data(), keys.size(),
                        amr::AmrNodeOwner<KeyType, decltype(owner)>{owner, numRanks_}, MPI_COMM_WORLD,
                        false, SIZE_MAX, true);
                    DeviceCoordsTuple physical;
                    geometry.apply(d_x.data(), d_x.size(), std::get<0>(physical), true);
                    geometry.apply(d_y.data(), d_y.size(), std::get<1>(physical), true);
                    geometry.apply(d_z.data(), d_z.size(), std::get<2>(physical), true);
                    set_physical_coordinates(std::move(physical));
                }
        }
    }
}

// Transfer data to GPU for computations
template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
void ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>::transferDataToGPU(
    const HostCoordsTuple& h_coords_,
    const HostConnectivityTuple& h_conn_,
    DeviceCoordsTuple& d_coords_,
    DeviceConnectivityTuple& d_conn_)
{
    if constexpr (std::is_same_v<AcceleratorTag, cstone::execution::Gpu>)
    {
        // Copy coordinate data from host to device
        copyTupleElements(d_coords_, h_coords_);

        // Copy connectivity data from host to device
        copyTupleElements(d_conn_, h_conn_);

        // Initialize properties (h values)
        d_props_ = std::tuple<DeviceVector<RealType>>(DeviceVector<RealType>(nodeCount_));
    }
}

// Transfer data to GPU for computations (including boundary info)
template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
void ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>::transferDataToGPU(
    const HostCoordsTuple& h_coords_,
    const HostConnectivityTuple& h_conn_,
    const HostBoundaryTuple& h_boundary_,
    DeviceCoordsTuple& d_coords_,
    DeviceConnectivityTuple& d_conn_,
    DeviceBoundaryTuple& d_boundary_)
{
    if constexpr (std::is_same_v<AcceleratorTag, cstone::execution::Gpu>)
    {
        // Copy coordinate data from host to device
        copyTupleElements(d_coords_, h_coords_);

        // Copy connectivity data from host to device
        copyTupleElements(d_conn_, h_conn_);

        // Copy boundary data from host to device
        std::get<0>(d_boundary_).resize(std::get<0>(h_boundary_).size());
        cudaCheckCall(cudaMemcpy(std::get<0>(d_boundary_).data(), std::get<0>(h_boundary_).data(),
                                 std::get<0>(h_boundary_).size() * sizeof(uint8_t), cudaMemcpyHostToDevice));

        // Initialize properties (h values)
        d_props_ = std::tuple<DeviceVector<RealType>>(DeviceVector<RealType>(nodeCount_));
    }
}

// Implementation of SFC-to-coordinate functions
template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
MARS_HOST_DEVICE std::tuple<RealType, RealType, RealType>
ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>::sfcToPhysicalCoordinate(KeyType sfcKey) const
{
    return decodeSfcToPhysical(sfcKey, getBoundingBox());
}

template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
MARS_HOST_DEVICE RealType
ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>::sfcToPhysicalCoordinateX(KeyType sfcKey) const
{
    return std::get<0>(decodeSfcToPhysical(sfcKey, getBoundingBox()));
}

template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
MARS_HOST_DEVICE RealType
ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>::sfcToPhysicalCoordinateY(KeyType sfcKey) const
{
    return std::get<1>(decodeSfcToPhysical(sfcKey, getBoundingBox()));
}

template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
MARS_HOST_DEVICE RealType
ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>::sfcToPhysicalCoordinateZ(KeyType sfcKey) const
{
    return std::get<2>(decodeSfcToPhysical(sfcKey, getBoundingBox()));
}

template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
MARS_HOST_DEVICE std::tuple<unsigned, unsigned, unsigned>
ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>::sfcToSpatialCoordinate(KeyType sfcKey) const
{
    return decodeSfcToIntegers(sfcKey, getBoundingBox());
}

template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
MARS_HOST_DEVICE unsigned
ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>::sfcToSpatialCoordinateX(KeyType sfcKey) const
{
    return std::get<0>(decodeSfcToIntegers(sfcKey, getBoundingBox()));
}

template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
MARS_HOST_DEVICE unsigned
ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>::sfcToSpatialCoordinateY(KeyType sfcKey) const
{
    return std::get<1>(decodeSfcToIntegers(sfcKey, getBoundingBox()));
}

template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
MARS_HOST_DEVICE unsigned
ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>::sfcToSpatialCoordinateZ(KeyType sfcKey) const
{
    return std::get<2>(decodeSfcToIntegers(sfcKey, getBoundingBox()));
}

template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
template<int I>
typename ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>::template DeviceVector<KeyType>
ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>::getConnectivity() const
{
    static_assert(I >= 0 && I < NodesPerElement, "Index out of range for element connectivity");
    return std::get<I>(d_conn_keys_);
}

template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
typename ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>::DeviceConnectivityTuple
ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>::getConnectivity() const
{
    return d_conn_keys_;
}

// Initialize d_conn_keys_ in constructor - missing resize calls
template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
void ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>::initializeConnectivityKeys()
{
    // Initialize all connectivity key vectors based on element type
    if constexpr (std::is_same_v<ElementTag, TetTag>)
    {
        std::get<0>(d_conn_keys_).resize(elementCount_);
        std::get<1>(d_conn_keys_).resize(elementCount_);
        std::get<2>(d_conn_keys_).resize(elementCount_);
        std::get<3>(d_conn_keys_).resize(elementCount_);
    }
    else if constexpr (std::is_same_v<ElementTag, HexTag>)
    {
        std::get<0>(d_conn_keys_).resize(elementCount_);
        std::get<1>(d_conn_keys_).resize(elementCount_);
        std::get<2>(d_conn_keys_).resize(elementCount_);
        std::get<3>(d_conn_keys_).resize(elementCount_);
        std::get<4>(d_conn_keys_).resize(elementCount_);
        std::get<5>(d_conn_keys_).resize(elementCount_);
        std::get<6>(d_conn_keys_).resize(elementCount_);
        std::get<7>(d_conn_keys_).resize(elementCount_);
    }
    else if constexpr (std::is_same_v<ElementTag, TriTag>)
    {
        std::get<0>(d_conn_keys_).resize(elementCount_);
        std::get<1>(d_conn_keys_).resize(elementCount_);
        std::get<2>(d_conn_keys_).resize(elementCount_);
    }
    else if constexpr (std::is_same_v<ElementTag, QuadTag>)
    {
        std::get<0>(d_conn_keys_).resize(elementCount_);
        std::get<1>(d_conn_keys_).resize(elementCount_);
        std::get<2>(d_conn_keys_).resize(elementCount_);
        std::get<3>(d_conn_keys_).resize(elementCount_);
    }
}

// ============================================================================
// Lazy initialization methods
// ============================================================================
template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
void ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>::ensureSfcMap() const
{
    if (d_localToGlobalSfcMap_.empty())
    {
        // Need to call non-const version, so cast away const
        const_cast<ElementDomain*>(this)->createLocalToGlobalSfcMap();
    }
}

template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
void ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>::ensureSideSets() const
{
    // Getters stay local: the file constructor and resync finish distribution first.
    if (storeSideSets_ && !meshFile_.empty() && !sideSetsBuilt_)
        throw std::logic_error("File-domain side sets were not prepared collectively");
}

template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
void ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>::loadSideSets()
{
    try
    {
        unsigned enabled = storeSideSets_ && !meshFile_.empty() ? 1 : 2, flags = enabled;
        if (numRanks_ > 1 && MPI_Allreduce(&enabled, &flags, 1, MPI_UNSIGNED, MPI_BOR, MPI_COMM_WORLD) != MPI_SUCCESS)
            throw std::runtime_error("Side-set setup agreement failed");
        if (flags == 3) throw std::invalid_argument("Side-set storage must be enabled on every rank or none");
        if (flags == 2) return;
        if constexpr (!std::is_same_v<ElementTag, TetTag> && !std::is_same_v<ElementTag, HexTag>)
            throw std::invalid_argument("Exodus side sets require Tet4 or Hex8 elements");
        else
        {
            ensureSfcMap();
            if (d_localToGlobalSfcMap_.size() > size_t(std::numeric_limits<int>::max()))
                throw std::runtime_error("Side-set local node index exceeds int capacity");

            auto prefix = side_set_prefix<KeyType>(numRanks_);
            std::vector<uint64_t> prefixes;
            if (!d_localToGlobalSfcMap_.empty())
            {
                // Sorted node keys give sorted prefixes. Download only their compact directory.
                const size_t capacity =
                    std::min(d_localToGlobalSfcMap_.size(),
                             size_t(uint64_t(1) << (std::numeric_limits<KeyType>::digits - prefix.shift)));
                thrust::device_vector<KeyType> d_prefixes(capacity);
                auto begin =
                    thrust::make_transform_iterator(thrust::device_pointer_cast(d_localToGlobalSfcMap_.data()), prefix);
                auto end = thrust::unique_copy(thrust::device, begin, begin + d_localToGlobalSfcMap_.size(),
                                               d_prefixes.begin());
                prefixes.resize(end - d_prefixes.begin());
                thrust::copy(d_prefixes.begin(), end, prefixes.begin());
            }
            SideSetDistribution distribution(prefixes, MPI_COMM_WORLD);
            SideSetNodeKey<RealType, KeyType> encode{box_};
            SideSetBatchPrefixes batch_prefixes(encode, prefix);
            SideSetBatchLookup<KeyType, decltype(encode)> batches(
                {d_localToGlobalSfcMap_.data(), numBlocks_ > 1 ? d_localToGlobalBlock_.data() : nullptr,
                 d_localToGlobalSfcMap_.size(), encode});
            using Hit = SideSetHit<KeyType>;
            std::map<std::string, std::map<std::pair<uint64_t, int>, Hit>> local_sets;
            std::map<std::string, std::map<uint64_t, std::array<KeyType, 3>>> local_faces;
            visitExodusSideSets<NodesPerElement>(
                meshFile_,
                [&](const std::string& name, const ExodusSideSetBatch& input)
                {
                    constexpr int corners = NodesPerElement == 4 ? 3 : 4;
                    auto& local           = local_sets[name];
                    auto routing          = batch_prefixes(input);
                    auto batch            = distribution.route<corners>(input, routing);
                    auto hits             = batches.resolve(batch, std::is_same_v<ElementTag, TetTag>);
                    cudaCheckCall(cudaGetLastError());
                    for (const auto& hit : hits)
                        if (hit.local >= 0) local.emplace(std::make_pair(hit.id, hit.block), hit);
                    if constexpr (std::is_same_v<ElementTag, TetTag>)
                    {
                        auto& faces = local_faces[name];
                        for (size_t f = 0; f < batch.face_ids.size(); ++f)
                        {
                            const auto& a = hits[batch.face_nodes[f * 3]];
                            const auto& b = hits[batch.face_nodes[f * 3 + 1]];
                            const auto& c = hits[batch.face_nodes[f * 3 + 2]];
                            if (a.local >= 0 && b.local >= 0 && c.local >= 0)
                                faces.emplace(batch.face_ids[f], std::array<KeyType, 3>{a.key, b.key, c.key});
                        }
                    }
                },
                rank_, numRanks_);

            std::map<std::string, SideSetEntry> built;
            for (const auto& [name, local] : local_sets)
            {
                std::vector<int> h_local;
                std::vector<KeyType> h_keys;
                for (const auto& [identity, hit] : local)
                {
                    h_local.push_back(hit.local);
                    h_keys.push_back(hit.key);
                }
                auto& entry = built[name];
                entry.d_keys.resize(h_keys.size());
                entry.d_local.resize(h_local.size());
                if (!h_keys.empty())
                {
                    thrust::copy(h_keys.begin(), h_keys.end(), thrust::device_pointer_cast(entry.d_keys.data()));
                    thrust::copy(h_local.begin(), h_local.end(), thrust::device_pointer_cast(entry.d_local.data()));
                }
                if constexpr (std::is_same_v<ElementTag, TetTag>)
                {
                    std::vector<KeyType> keys;
                    for (const auto& [id, face] : local_faces[name])
                        keys.insert(keys.end(), face.begin(), face.end());
                    entry.d_face_keys.resize(keys.size());
                    if (!keys.empty())
                        thrust::copy(keys.begin(), keys.end(), thrust::device_pointer_cast(entry.d_face_keys.data()));
                    entry.has_faces = true;
                }
            }
            sideSets_      = std::move(built);
            sideSetsBuilt_ = true;
        }
    }
    catch (const std::exception&)
    {
        if (numRanks_ > 1) MPI_Abort(MPI_COMM_WORLD, 1);
        throw;
    }
}

template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
void ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>::ensureAdjacency() const
{
    if (!adjacency_)
    {
        // Adjacency needs the SFC map to be built first
        ensureSfcMap();
        adjacency_ = std::make_unique<AdjacencyData<ElementTag, RealType, KeyType, AcceleratorTag>>(*this);
    }
}

template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
void ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>::ensureHalo() const
{
    if (!halo_)
    {
        // Halo data needs the SFC map to be built first (for correct nodeCount)
        ensureSfcMap();
        // HaloData now works directly with SFC keys - no adjacency needed!
        halo_ = std::make_unique<HaloData<ElementTag, RealType, KeyType, AcceleratorTag>>(*this);
        // Build the per-node halo topology immediately. Its constructor also
        // fixes duplicate ownership (lowest-rank-wins via Allgatherv) which
        // must happen BEFORE any caller reads d_nodeOwnership_ to size DOF
        // mappings or build sparsity.
        if (numRanks_ > 1)
        {
            nodeHaloTopo_ = std::make_unique<NodeHaloTopology<ElementTag, RealType, KeyType, AcceleratorTag>>(*this);
        }
    }
}

template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
void ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>::ensureCoordinateCache() const
{
    if (!coordCache_)
    {
        coordCache_ = std::make_unique<CoordinateCache<ElementTag, RealType, KeyType, AcceleratorTag>>(*this);
        std::cout << "Rank " << rank_ << " cached coordinates lazily." << std::endl;
    }
}

template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
void ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>::ensureNodeHaloTopo() const
{
    if (!nodeHaloTopo_)
    {
        ensureHalo();
        // Single-rank ownership needs no halo, but the public accessor still returns an empty topology.
        if (!nodeHaloTopo_)
            nodeHaloTopo_ = std::make_unique<NodeHaloTopology<ElementTag, RealType, KeyType, AcceleratorTag>>(*this);
    }
}

// ============================================================================
// AdjacencyData implementation
// ============================================================================
template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
AdjacencyData<ElementTag, RealType, KeyType, AcceleratorTag>::AdjacencyData(
    const ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>& domain)
{
    createElementToNodeLocalIdMap(domain);
    buildNodeToElementMap(domain);
}

template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
void AdjacencyData<ElementTag, RealType, KeyType, AcceleratorTag>::createElementToNodeLocalIdMap(
    const ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>& domain)
{
    if constexpr (std::is_same_v<AcceleratorTag, cstone::execution::Gpu>)
    {
        size_t elementCount = domain.getElementCount();

        // Resize local ID connectivity to match element count
        if constexpr (NodesPerElement >= 1) std::get<0>(d_conn_local_ids_).resize(elementCount);
        if constexpr (NodesPerElement >= 2) std::get<1>(d_conn_local_ids_).resize(elementCount);
        if constexpr (NodesPerElement >= 3) std::get<2>(d_conn_local_ids_).resize(elementCount);
        if constexpr (NodesPerElement >= 4) std::get<3>(d_conn_local_ids_).resize(elementCount);
        if constexpr (NodesPerElement >= 5) std::get<4>(d_conn_local_ids_).resize(elementCount);
        if constexpr (NodesPerElement >= 6) std::get<5>(d_conn_local_ids_).resize(elementCount);
        if constexpr (NodesPerElement >= 7) std::get<6>(d_conn_local_ids_).resize(elementCount);
        if constexpr (NodesPerElement >= 8) std::get<7>(d_conn_local_ids_).resize(elementCount);
        if (elementCount == 0) return;

        int blockSize = 256;
        int numBlocks = (elementCount + blockSize - 1) / blockSize;

        // Map SFC keys to local IDs for each connectivity array. Multi-block meshes resolve on
        // (key, block) so coincident nodes on different element blocks map to distinct local ids.
        const bool multiBlock = domain.numBlocks_ > 1;
        auto mapKernel = [&](auto I)
        {
            if (multiBlock)
            {
                mapSfcBlockToLocalIdKernel<<<numBlocks, blockSize>>>(
                    thrust::raw_pointer_cast(std::get<I>(domain.d_conn_keys_).data()),
                    thrust::raw_pointer_cast(domain.d_elemBlock_.data()),
                    thrust::raw_pointer_cast(std::get<I>(d_conn_local_ids_).data()),
                    thrust::raw_pointer_cast(domain.d_localToGlobalSfcMap_.data()),
                    thrust::raw_pointer_cast(domain.d_localToGlobalBlock_.data()),
                    elementCount, domain.getNodeCount());
            }
            else
            {
                mapSfcToLocalIdKernel<<<numBlocks, blockSize>>>(
                    thrust::raw_pointer_cast(std::get<I>(domain.d_conn_keys_).data()),
                    thrust::raw_pointer_cast(std::get<I>(d_conn_local_ids_).data()),
                    thrust::raw_pointer_cast(domain.d_localToGlobalSfcMap_.data()), elementCount,
                    domain.getNodeCount());
            }
            cudaCheckError();
        };

        // Call for each connectivity index
        [&]<size_t... Is>(std::index_sequence<Is...>)
        { (mapKernel(std::integral_constant<size_t, Is>{}), ...); }(std::make_index_sequence<NodesPerElement>{});
    }
}

template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
void AdjacencyData<ElementTag, RealType, KeyType, AcceleratorTag>::buildNodeToElementMap(
    const ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>& domain)
{
    if constexpr (std::is_same_v<AcceleratorTag, cstone::execution::Gpu>)
    {
        size_t elementCount           = domain.getElementCount();
        size_t nodeCount              = domain.getNodeCount();
        size_t numConnectivityEntries = elementCount * NodesPerElement;

        if (numConnectivityEntries == 0)
        {
            d_nodeToElementOffsets_.resize(nodeCount + 1);
            thrust::fill(
                thrust::device, thrust::device_ptr<KeyType>(thrust::raw_pointer_cast(d_nodeToElementOffsets_.data())),
                thrust::device_ptr<KeyType>(thrust::raw_pointer_cast(d_nodeToElementOffsets_.data()) + nodeCount + 1),
                KeyType(0));
            d_nodeToElementList_.resize(0);
            return;
        }

        // Step 1: Create flat list of (local_node_id, element_id) pairs
        DeviceVector<KeyType> flatNodeIds(numConnectivityEntries);
        DeviceVector<KeyType> flatElemIds(numConnectivityEntries);

        // Copy connectivity to flat arrays
        auto copyFlat = [&]<size_t I>(std::integral_constant<size_t, I>)
        {
            size_t offset = I * elementCount;
            thrust::copy(thrust::device,
                         thrust::device_ptr<KeyType>(thrust::raw_pointer_cast(std::get<I>(d_conn_local_ids_).data())),
                         thrust::device_ptr<KeyType>(thrust::raw_pointer_cast(std::get<I>(d_conn_local_ids_).data()) +
                                                     elementCount),
                         thrust::device_ptr<KeyType>(thrust::raw_pointer_cast(flatNodeIds.data()) + offset));
            thrust::sequence(
                thrust::device, thrust::device_ptr<KeyType>(thrust::raw_pointer_cast(flatElemIds.data()) + offset),
                thrust::device_ptr<KeyType>(thrust::raw_pointer_cast(flatElemIds.data()) + offset + elementCount));
        };

        [&]<size_t... Is>(std::index_sequence<Is...>)
        { (copyFlat(std::integral_constant<size_t, Is>{}), ...); }(std::make_index_sequence<NodesPerElement>{});

        // Step 2: Sort by node ID to group all elements per node
        thrust::sort_by_key(
            thrust::device, thrust::device_ptr<KeyType>(thrust::raw_pointer_cast(flatNodeIds.data())),
            thrust::device_ptr<KeyType>(thrust::raw_pointer_cast(flatNodeIds.data()) + flatNodeIds.size()),
            thrust::device_ptr<KeyType>(thrust::raw_pointer_cast(flatElemIds.data())));

        // Step 3: Build CSR structure using reduce_by_key
        DeviceVector<KeyType> uniqueNodeIds(nodeCount);
        DeviceVector<KeyType> countsPerNode(nodeCount);

        auto new_end = thrust::reduce_by_key(
            thrust::device, thrust::device_ptr<KeyType>(thrust::raw_pointer_cast(flatNodeIds.data())),
            thrust::device_ptr<KeyType>(thrust::raw_pointer_cast(flatNodeIds.data()) + flatNodeIds.size()),
            thrust::constant_iterator<KeyType>(1),
            thrust::device_ptr<KeyType>(thrust::raw_pointer_cast(uniqueNodeIds.data())),
            thrust::device_ptr<KeyType>(thrust::raw_pointer_cast(countsPerNode.data())));

        uniqueNodeIds.resize(new_end.first -
                             thrust::device_ptr<KeyType>(thrust::raw_pointer_cast(uniqueNodeIds.data())));
        countsPerNode.resize(new_end.second -
                             thrust::device_ptr<KeyType>(thrust::raw_pointer_cast(countsPerNode.data())));

        // Step 4: Build offset array (prefix sum of counts)
        d_nodeToElementOffsets_.resize(nodeCount + 1);
        thrust::fill(thrust::device,
                     thrust::device_ptr<KeyType>(thrust::raw_pointer_cast(d_nodeToElementOffsets_.data())),
                     thrust::device_ptr<KeyType>(thrust::raw_pointer_cast(d_nodeToElementOffsets_.data()) +
                                                 d_nodeToElementOffsets_.size()),
                     KeyType(0));

        thrust::scatter(
            thrust::device, thrust::device_ptr<KeyType>(thrust::raw_pointer_cast(countsPerNode.data())),
            thrust::device_ptr<KeyType>(thrust::raw_pointer_cast(countsPerNode.data()) + countsPerNode.size()),
            thrust::device_ptr<KeyType>(thrust::raw_pointer_cast(uniqueNodeIds.data())),
            thrust::device_ptr<KeyType>(thrust::raw_pointer_cast(d_nodeToElementOffsets_.data()) + 1));

        thrust::inclusive_scan(thrust::device,
                               thrust::device_ptr<KeyType>(thrust::raw_pointer_cast(d_nodeToElementOffsets_.data())),
                               thrust::device_ptr<KeyType>(thrust::raw_pointer_cast(d_nodeToElementOffsets_.data()) +
                                                           d_nodeToElementOffsets_.size()),
                               thrust::device_ptr<KeyType>(thrust::raw_pointer_cast(d_nodeToElementOffsets_.data())));

        // Step 5: Copy the element list
        d_nodeToElementList_ = flatElemIds;
    }
}

// ============================================================================
// HaloData implementation
// ============================================================================
template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
HaloData<ElementTag, RealType, KeyType, AcceleratorTag>::HaloData(
    const ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>& domain)
{
    // Build halo elements first, then ownership (so Phase 3 can detect shared nodes)
    buildHaloElementIndices(domain);
    buildNodeOwnership(domain);
}

template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
void HaloData<ElementTag, RealType, KeyType, AcceleratorTag>::buildHaloElementIndices(
    const ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>& domain)
{
    if constexpr (std::is_same_v<AcceleratorTag, cstone::execution::Gpu>)
    {
        auto haloRanges = domain.haloElementRanges();

        // Calculate total halo count
        size_t totalHalos = 0;
        for (auto [start, end] : haloRanges)
        {
            totalHalos += (end - start);
        }

        if (totalHalos == 0)
        {
            d_haloElementIndices_.resize(0);
            return;
        }

        d_haloElementIndices_.resize(totalHalos);

        // Flatten the ranges into a single contiguous vector
        size_t offset = 0;
        for (auto [start, end] : haloRanges)
        {
            size_t rangeSize = end - start;
            thrust::sequence(
                thrust::device,
                thrust::device_ptr<KeyType>(thrust::raw_pointer_cast(d_haloElementIndices_.data()) + offset),
                thrust::device_ptr<KeyType>(thrust::raw_pointer_cast(d_haloElementIndices_.data()) + offset +
                                            rangeSize),
                start);
            offset += rangeSize;
        }
    }
}

// ============================================================================
// CoordinateCache implementation
// ============================================================================
template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
CoordinateCache<ElementTag, RealType, KeyType, AcceleratorTag>::CoordinateCache(
    const ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>& domain)
{
    if constexpr (std::is_same_v<AcceleratorTag, cstone::execution::Gpu>)
    {
        size_t nodeCount = domain.getNodeCount();
        d_node_x_.resize(nodeCount);
        d_node_y_.resize(nodeCount);
        d_node_z_.resize(nodeCount);
        if (nodeCount == 0) return;

        // Decode all SFC keys to coordinates (parallel kernel)
        int blockSize = 256;
        int numBlocks = (nodeCount + blockSize - 1) / blockSize;
        decodeAllNodesKernel<<<numBlocks, blockSize>>>(
            thrust::raw_pointer_cast(domain.getLocalToGlobalSfcMap().data()),
            thrust::raw_pointer_cast(d_node_x_.data()), thrust::raw_pointer_cast(d_node_y_.data()),
            thrust::raw_pointer_cast(d_node_z_.data()), nodeCount, domain.getBoundingBox());
        cudaCheckError();

        if (std::getenv("MARS_VERBOSE_MESH"))
            std::cout << "Rank " << domain.rank() << " cached " << nodeCount << " node coordinates." << std::endl;
    }
}

// ============================================================================
// OriginalCoordinates implementation
// ============================================================================
template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
OriginalCoordinates<ElementTag, RealType, KeyType, AcceleratorTag>::OriginalCoordinates(size_t nodeCount)
{
    // Allocate storage for exact original coordinates
    // Actual values will be filled during sync() after node reordering
    d_node_x_.resize(nodeCount);
    d_node_y_.resize(nodeCount);
    d_node_z_.resize(nodeCount);
}

// Helper to populate the ConnPtrs struct from tuple
template<typename KeyType, size_t... Is, typename Tuple>
auto makeConnPtrs(const Tuple& tuple, std::index_sequence<Is...>)
{
    ConnPtrs<KeyType, sizeof...(Is)> result;
    ((result.ptrs[Is] = thrust::raw_pointer_cast(std::get<Is>(tuple).data())), ...);
    return result;
}

// Lexicographic (key, block) order for the multi-block node-identity dedup. Two independent
// template params because thrust compares a materialized value tuple against a tuple-of-references
// proxy -- the two operands are DIFFERENT types, so a single-T operator() fails to deduce.
struct SfcBlockLess
{
    template<typename Ta, typename Tb>
    __host__ __device__ bool operator()(const Ta& a, const Tb& b) const
    {
        if (thrust::get<0>(a) != thrust::get<0>(b)) return thrust::get<0>(a) < thrust::get<0>(b);
        return thrust::get<1>(a) < thrust::get<1>(b);
    }
};
struct SfcBlockEqual
{
    template<typename Ta, typename Tb>
    __host__ __device__ bool operator()(const Ta& a, const Tb& b) const
    {
        return thrust::get<0>(a) == thrust::get<0>(b) && thrust::get<1>(a) == thrust::get<1>(b);
    }
};

template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
void ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>::createLocalToGlobalSfcMap()
{
    if constexpr (std::is_same_v<AcceleratorTag, cstone::execution::Gpu>)
    {
        // 1. Gather all node SFC keys from the element connectivity lists into a single flat vector
        size_t numConnectivityEntries = elementCount_ * NodesPerElement;
        if (numConnectivityEntries == 0)
        {
            nodeCount_ = 0;
            d_localToGlobalSfcMap_.resize(0);
            d_localToGlobalBlock_.resize(0);
            return;
        }

        auto conn_ptrs = makeConnPtrs<KeyType>(d_conn_keys_, std::make_index_sequence<NodesPerElement>{});
        int blockSize = 256;
        int numBlocks = (elementCount_ + blockSize - 1) / blockSize;

        if (numBlocks_ <= 1)
        {
            // Single-block fast path: node identity = SFC key. Pure radix sort + unique
            // (byte-identical to the original behavior; no block arrays retained).
            DeviceVector<KeyType> allNodeKeys(numConnectivityEntries);
            flattenConnectivityKernel<<<numBlocks, blockSize>>>(
                conn_ptrs, thrust::raw_pointer_cast(allNodeKeys.data()), elementCount_);
            cudaCheckError();

            auto start = thrust::device_ptr<KeyType>(thrust::raw_pointer_cast(allNodeKeys.data()));
            auto end   = start + allNodeKeys.size();
            thrust::sort(thrust::device, start, end);
            auto newEnd = thrust::unique(thrust::device, start, end);
            allNodeKeys.resize(newEnd - start);

            d_localToGlobalSfcMap_ = std::move(allNodeKeys);
            d_localToGlobalBlock_.resize(0);
            nodeCount_ = d_localToGlobalSfcMap_.size();
        }
        else
        {
            // Multi-block: node identity = (key, block). Flatten (key, block) per connectivity
            // entry and sort + unique on the PAIR, so two coincident nodes on different element
            // blocks stay separate. This comparison sort runs ONLY for multi-block meshes; the
            // single-block hot path above keeps radix.
            DeviceVector<KeyType> allKeys(numConnectivityEntries);
            DeviceVector<int>     allBlocks(numConnectivityEntries);
            flattenConnKeyBlockKernel<<<numBlocks, blockSize>>>(
                conn_ptrs, thrust::raw_pointer_cast(d_elemBlock_.data()),
                thrust::raw_pointer_cast(allKeys.data()), thrust::raw_pointer_cast(allBlocks.data()),
                elementCount_);
            cudaCheckError();

            auto kb = thrust::make_zip_iterator(thrust::make_tuple(
                thrust::device_ptr<KeyType>(thrust::raw_pointer_cast(allKeys.data())),
                thrust::device_ptr<int>(thrust::raw_pointer_cast(allBlocks.data()))));
            thrust::sort(thrust::device, kb, kb + numConnectivityEntries, SfcBlockLess{});
            auto kbEnd = thrust::unique(thrust::device, kb, kb + numConnectivityEntries, SfcBlockEqual{});
            size_t uniqueCount = static_cast<size_t>(kbEnd - kb);

            allKeys.resize(uniqueCount);
            allBlocks.resize(uniqueCount);
            d_localToGlobalSfcMap_ = std::move(allKeys);
            d_localToGlobalBlock_  = std::move(allBlocks);
            nodeCount_ = uniqueCount;
        }
    }
}

// ============================================================================
// resyncFromDevice: AMR rebuild path that reuses the cstone Domain object
// ============================================================================
// Diagnosis (cube256/16, AMR Level 1, 977M elements):
//   focusTree.converge:  2942 ms  (firstCall_-only; 80% of cstone sync time)
//   focusTree.updateTree: 421 ms
//   setupHalos:            78 ms
//   ... others, summing to ~650 ms outside converge
//
// Saving converge alone is ~2.5 s per AMR rebuild at this scale. At Gordon-Bell
// scale (10^5+ ranks), firstCall_=true also fires the global-octree Allgather
// inside distribute(), which scales as O(numRanks * bucketSize) host-side work
// and becomes the actual scaling wall. Reusing the Domain bypasses both.
//
// Mechanism:
//   - cstone::Domain::sync() runs `if (firstCall_) focusTree_.converge();`
//   - On second and subsequent calls, firstCall_=false, converge is skipped
//   - The do-while retry loop in cstone sync() handles element-count change
//     via updateTree's incremental rebalance (cstone's design intent: "particles
//     moved between syncs" — AMR is a more aggressive case of that)
template<typename ElementTag, typename RealType, typename KeyType, typename AcceleratorTag>
void ElementDomain<ElementTag, RealType, KeyType, AcceleratorTag>::resyncFromDevice(
    DeviceCoordsTuple&& d_coords_new,
    DeviceConnectivityTuple&& d_conn_new)
{
    if constexpr (!std::is_same_v<AcceleratorTag, cstone::execution::Gpu>)
    {
        throw std::runtime_error("resyncFromDevice requires the GPU execution policy");
    }

    if (!domain_)
    {
        throw std::runtime_error("resyncFromDevice: cstone Domain has not been constructed yet");
    }

    auto& d_x = std::get<0>(d_coords_new);
    auto& d_y = std::get<1>(d_coords_new);
    auto& d_z = std::get<2>(d_coords_new);

    nodeCount_    = d_x.size();
    elementCount_ = std::get<0>(d_conn_new).size();

    // Recompute bounding box. AMR refinement preserves geometric extents in
    // theory, but recomputing is cheap (< 1 ms) and protects against any
    // floating-point drift in refinement coords.
    RealType lxmin, lxmax, lymin, lymax, lzmin, lzmax;
    {
        auto xb = thrust::device_pointer_cast(d_x.data());
        auto yb = thrust::device_pointer_cast(d_y.data());
        auto zb = thrust::device_pointer_cast(d_z.data());
        lxmin = mars::reduce(xb, xb + nodeCount_, std::numeric_limits<RealType>::max(),    thrust::minimum<RealType>());
        lxmax = mars::reduce(xb, xb + nodeCount_, std::numeric_limits<RealType>::lowest(), thrust::maximum<RealType>());
        lymin = mars::reduce(yb, yb + nodeCount_, std::numeric_limits<RealType>::max(),    thrust::minimum<RealType>());
        lymax = mars::reduce(yb, yb + nodeCount_, std::numeric_limits<RealType>::lowest(), thrust::maximum<RealType>());
        lzmin = mars::reduce(zb, zb + nodeCount_, std::numeric_limits<RealType>::max(),    thrust::minimum<RealType>());
        lzmax = mars::reduce(zb, zb + nodeCount_, std::numeric_limits<RealType>::lowest(), thrust::maximum<RealType>());
    }

    auto mpiType = std::is_same_v<RealType, double> ? MPI_DOUBLE : MPI_FLOAT;
    RealType gxmin, gxmax, gymin, gymax, gzmin, gzmax;
    MPI_Allreduce(&lxmin, &gxmin, 1, mpiType, MPI_MIN, MPI_COMM_WORLD);
    MPI_Allreduce(&lxmax, &gxmax, 1, mpiType, MPI_MAX, MPI_COMM_WORLD);
    MPI_Allreduce(&lymin, &gymin, 1, mpiType, MPI_MIN, MPI_COMM_WORLD);
    MPI_Allreduce(&lymax, &gymax, 1, mpiType, MPI_MAX, MPI_COMM_WORLD);
    MPI_Allreduce(&lzmin, &gzmin, 1, mpiType, MPI_MIN, MPI_COMM_WORLD);
    MPI_Allreduce(&lzmax, &gzmax, 1, mpiType, MPI_MAX, MPI_COMM_WORLD);

    RealType pad = RealType(0.05);
    RealType rx  = gxmax - gxmin, ry = gymax - gymin, rz = gzmax - gzmin;
    {
        using BT = cstone::BoundaryType;
        const bool px = (periodicAxesMask_ & 1) != 0;
        const bool py = (periodicAxesMask_ & 2) != 0;
        const bool pz = (periodicAxesMask_ & 4) != 0;
        // Keep the periodic extent fixed across AMR resync (reuse the old
        // periodic bounds from box_; open axes re-pad from the new coords).
        RealType xlo = px ? box_.xmin() : (gxmin - pad * rx);
        RealType xhi = px ? box_.xmax() : (gxmax + pad * rx);
        RealType ylo = py ? box_.ymin() : (gymin - pad * ry);
        RealType yhi = py ? box_.ymax() : (gymax + pad * ry);
        RealType zlo = pz ? box_.zmin() : (gzmin - pad * rz);
        RealType zhi = pz ? box_.zmax() : (gzmax + pad * rz);
        box_ = cstone::Box<RealType>(xlo, xhi, ylo, yhi, zlo, zhi,
                                     px ? BT::periodic : BT::open,
                                     py ? BT::periodic : BT::open,
                                     pz ? BT::periodic : BT::open);
    }
    // NOTE: cstone Domain captured the OLD box at construction; cstone's
    // Box is mostly used by sync() at call time (passed via box() accessor),
    // so the new bbox is picked up on the next sync(). If cstone caches box
    // internally between syncs, we may need a setter. Verified by inspection
    // that cstone Domain stores box in global_ and reads it via global_.box()
    // at sync time, so this is safe.

    // Reset all lazy-cached state. They'll re-init on next access against the
    // new mesh. Storage of the prior versions is freed here (RAII via unique_ptr).
    adjacency_.reset();
    halo_.reset();
    nodeHaloTopo_.reset();
    coordCache_.reset();
    originalCoords_.reset();

    // Boundary local IDs change with the partition. File domains reload their
    // distributed boundary slices after sync; device AMR domains receive transferred sets.
    sideSets_.clear();
    sideSetsBuilt_ = false;

    // Clear per-instance device vectors that depend on element/node counts.
    // The actual storage will be re-allocated by sync() / lazy init.
    // (cstone::DeviceVector exposes resize() but not clear().)
    d_elemSfcCodes_.resize(0);
    d_elemToNodeMap_.resize(0);
    d_localToGlobalSfcMap_.resize(0);
    d_localToGlobalNodeMap_.resize(0);
    // d_conn_keys_ and d_props_ are rebuilt during sync(); explicit clear()
    // not strictly needed, but reduces peak memory footprint during the
    // transition.

    // Allocate per-element h-property storage at the new size. (sync() expects
    // d_props_ to exist; calculateCharacteristicSizes populates it.)
    std::get<0>(d_props_).resize(nodeCount_);

    // Move the new mesh into local variables (sync() reads them by const ref).
    DeviceConnectivityTuple d_conn_local   = std::move(d_conn_new);
    DeviceCoordsTuple       d_coords_local = std::move(d_coords_new);
    calculateCharacteristicSizes(d_conn_local, d_coords_local);

    // CRITICAL: cstone Domain's bufDesc_/layout_/focusTree state was
    // initialized on firstCall_ to the OLD particle distribution and does not
    // auto-reset on count change. setEndIndex() alone is insufficient (only
    // updates bufDesc_.end; .start/.size and focus-tree rebalanceStatus_ stay
    // stale → segfault on next updateTree precondition).
    //
    // The cstone patch (scripts/patch_cstone_amr_reset.py) adds
    // resetForAMRRefinement(newCount) which resets every persistent field that
    // makes "AMR-style sync after refinement" work:
    //   - bufDesc_.{start,end,size} → {0, newCount, newCount}
    //   - prevBufDesc_              → match new bufDesc_
    //   - layout_                   → {0, newCount}
    //   - focusTree_.{prevFocusStart,prevFocusEnd,rebalanceStatus_}
    //
    // After this, cstone's distribute() rebuilds global_ from scratch (it
    // does so regardless of firstCall_), updateMinMac re-arms rebalanceStatus_
    // back to `valid`, and updateTree runs incrementally on the new
    // distribution. firstCall_ stays `false` so the expensive converge() loop
    // is skipped — that's the win we're after.
    domain_->resetForAMRRefinement(static_cast<cstone::LocalIndex>(elementCount_));

    logGpuMemAroundSync(rank_, "pre-resync");
    // Calls cstone Domain::sync() under the hood. Since domain_ already had
    // a successful first sync, firstCall_=false on entry → converge skipped.
    sync(d_conn_local, d_coords_local);
    logGpuMemAroundSync(rank_, "post-resync");
    loadSideSets();

    if (rank_ == 0)
    {
        std::cout << "Rank " << rank_ << " resynced " << ElementTag::Name
                  << " domain (Domain reuse, no firstCall_ converge) with "
                  << nodeCount_ << " nodes and " << elementCount_ << " elements." << std::endl;
    }
}

} // namespace mars
