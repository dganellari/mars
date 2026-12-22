#pragma once

// Which faces of each own Hex8 or Tet4 are split: one coarse face against four finer elements.
//
// The refiner keeps a record of every split edge and face that is still an edge or face of an own element
// (ElementDomain::refinement_constraints: node, parent count, sorted parent keys). A record with four parents is a
// split face, named by its corner keys, and it belongs to exactly one own element: the coarse one. Each face of an
// own element is looked up by its sorted corner keys. mars_cvfem_hanging_element.hpp adds the face's flux pieces.

#include "../domain.hpp"
#include "mars_cvfem_hanging_element.hpp"
#include "../utils/mars_gpu_reduce.hpp"

#include <thrust/binary_search.h>
#include <thrust/copy.h>
#include <thrust/device_vector.h>
#include <thrust/execution_policy.h>
#include <thrust/iterator/counting_iterator.h>
#include <thrust/sort.h>
#include <thrust/transform.h>
#include <thrust/unique.h>

#include <cstdio>
#include <mpi.h>

namespace mars
{
namespace fem
{

template<typename KeyType>
struct SplitFace
{
    KeyType k[4];
};

template<typename KeyType>
struct SplitFaceLess
{
    __host__ __device__ bool operator()(const SplitFace<KeyType>& a, const SplitFace<KeyType>& b) const
    {
        for (int i = 0; i < 4; ++i)
            if (a.k[i] != b.k[i]) return a.k[i] < b.k[i];
        return false;
    }
};

template<typename KeyType>
struct SplitFaceEqual
{
    __host__ __device__ bool operator()(const SplitFace<KeyType>& a, const SplitFace<KeyType>& b) const
    {
        return a.k[0] == b.k[0] && a.k[1] == b.k[1] && a.k[2] == b.k[2] && a.k[3] == b.k[3];
    }
};

template<typename KeyType>
struct SplitFaceRecord
{
    const KeyType* records;
    __host__ __device__ bool operator()(size_t r) const { return records[6 * r + 1] == KeyType(4); }
};

template<typename KeyType>
struct SplitFaceOf
{
    const KeyType* records;
    __host__ __device__ SplitFace<KeyType> operator()(size_t r) const
    {
        SplitFace<KeyType> f;
        for (int i = 0; i < 4; ++i)
            f.k[i] = records[6 * r + 2 + i];
        return f;
    }
};

template<typename KeyType>
struct HexCorners
{
    const KeyType* c[8];
};

// Bit 2 d + side of mask[e] for each face of own element e whose sorted corner keys name a split face
template<typename KeyType>
__global__ void splitFaceMaskKernel(HexCorners<KeyType> conn, size_t first, size_t own, const KeyType* key,
                                    const SplitFace<KeyType>* faces, size_t numFaces, uint8_t* mask)
{
    const size_t t = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (t >= own) return;
    const size_t e = first + t;
    unsigned bits  = 0;
    for (int d = 0; d < 3; ++d)
        for (int side = 0; side < 2; ++side)
        {
            SplitFace<KeyType> f;
            int n = 0;
            for (int c = 0; c < 8; ++c)
                if (cvfem_hex::sign(c, d) == (side ? 1 : -1)) f.k[n++] = key[conn.c[c][e]];
            for (int i = 1; i < 4; ++i) // insertion sort of 4 keys
                for (int j = i; j > 0 && f.k[j - 1] > f.k[j]; --j)
                {
                    const KeyType tmp = f.k[j];
                    f.k[j]            = f.k[j - 1];
                    f.k[j - 1]        = tmp;
                }
            if (thrust::binary_search(thrust::seq, faces, faces + numFaces, f, SplitFaceLess<KeyType>{}))
                bits |= 1u << (2 * d + side);
        }
    mask[e] = uint8_t(bits);
}

struct PopCount
{
    __host__ __device__ int operator()(uint8_t b) const
    {
        int n = 0;
        for (int i = 0; i < 6; ++i)
            n += (b >> i) & 1;
        return n;
    }
};

// One byte per element slot: the split faces of the own elements, 0 for the halo ones. Aborts collectively if a
// split-face record names no face of an own element.
template<typename KeyType, typename RealType>
thrust::device_vector<uint8_t> splitFaceMask(const ElementDomain<HexTag, RealType, KeyType, cstone::execution::Gpu>& domain)
{
    const size_t numElements = domain.getElementCount(), first = domain.startIndex(),
                 own = domain.localElementCount();
    thrust::device_vector<uint8_t> mask(numElements, 0);

    const auto& records   = domain.refinement_constraints();
    const size_t numRecs  = records.size() / 6;
    thrust::device_vector<size_t> faceRecs(numRecs);
    const size_t numFaces = thrust::copy_if(thrust::device, thrust::counting_iterator<size_t>(0),
                                            thrust::counting_iterator<size_t>(numRecs), faceRecs.begin(),
                                            SplitFaceRecord<KeyType>{records.data()}) -
                            faceRecs.begin();
    thrust::device_vector<SplitFace<KeyType>> faces(numFaces);
    thrust::transform(thrust::device, faceRecs.begin(), faceRecs.begin() + numFaces, faces.begin(),
                      SplitFaceOf<KeyType>{records.data()});
    thrust::sort(thrust::device, faces.begin(), faces.end(), SplitFaceLess<KeyType>{});
    const size_t numUnique =
        thrust::unique(thrust::device, faces.begin(), faces.end(), SplitFaceEqual<KeyType>{}) - faces.begin();

    const auto& conn = domain.getElementToNodeConnectivity();
    HexCorners<KeyType> c;
    [&]<std::size_t... I>(std::index_sequence<I...>) { ((c.c[I] = std::get<I>(conn).data()), ...); }
    (std::make_index_sequence<8>{});
    if (own > 0)
        splitFaceMaskKernel<KeyType><<<unsigned((own + 255) / 256), 256>>>(
            c, first, own, domain.getLocalToGlobalSfcMap().data(), thrust::raw_pointer_cast(faces.data()), numUnique,
            thrust::raw_pointer_cast(mask.data()));
    cudaCheckError();

    // Every split face belongs to one own element, and only to it.
    // mars::transformReduce, not Thrust's: each Thrust reduction is a separate set of rocPRIM kernels on AMD.
    long long found = numElements ? mars::transformReduce(mask.begin(), mask.end(), PopCount{}, 0LL,
                                                          thrust::plus<long long>())
                                  : 0;
    long long counts[2] = {found, (long long)numUnique};
    long long bad       = counts[0] != counts[1];
    MPI_Allreduce(MPI_IN_PLACE, &bad, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
    if (bad)
    {
        std::fprintf(stderr, "splitFaceMask: rank %d found %lld split faces on own elements for %lld records\n",
                     domain.rank(), counts[0], counts[1]);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    return mask;
}

// Tets. The refiner records only split edges (two parents), since a red-refined tet face has no centre node. A
// face of an own tet is split when its three edges are split and one of the four finer triangles is a face of a
// local element, own or halo: three split edges alone do not decide it, since refined tets around a face can
// split its edges while both tets on the face stay coarse. A rank holds the whole star of each node it owns, so
// it holds the corner triangle of any face corner it owns.
template<typename KeyType>
struct SplitEdge
{
    KeyType a, b, m; // sorted parents, midpoint
};

template<typename KeyType>
struct SplitEdgeLess
{
    __host__ __device__ bool operator()(const SplitEdge<KeyType>& x, const SplitEdge<KeyType>& y) const
    {
        return x.a != y.a ? x.a < y.a : x.b < y.b;
    }
};

template<typename KeyType>
struct SplitEdgeOf
{
    const KeyType* records;
    __host__ __device__ SplitEdge<KeyType> operator()(size_t r) const
    {
        return {records[6 * r + 2], records[6 * r + 3], records[6 * r]};
    }
};

template<typename KeyType>
struct SplitEdgeRecord
{
    const KeyType* records;
    __host__ __device__ bool operator()(size_t r) const { return records[6 * r + 1] == KeyType(2); }
};

template<typename KeyType>
struct Triangle
{
    KeyType k[3];
};

template<typename KeyType>
struct TriangleLess
{
    __host__ __device__ bool operator()(const Triangle<KeyType>& x, const Triangle<KeyType>& y) const
    {
        for (int i = 0; i < 3; ++i)
            if (x.k[i] != y.k[i]) return x.k[i] < y.k[i];
        return false;
    }
};

template<typename KeyType>
__host__ __device__ inline Triangle<KeyType> sortedTriangle(KeyType a, KeyType b, KeyType c)
{
    if (a > b) { KeyType t = a; a = b; b = t; }
    if (b > c) { KeyType t = b; b = c; c = t; }
    if (a > b) { KeyType t = a; a = b; b = t; }
    return {{a, b, c}};
}

template<typename KeyType>
struct TetCorners
{
    const KeyType* c[4];
};

// The 4 faces of every local element (face b opposite corner b), corner keys sorted.
template<typename KeyType>
__global__ void tetFacesKernel(TetCorners<KeyType> conn, size_t numElements, const KeyType* key,
                               Triangle<KeyType>* faces)
{
    const size_t e = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (e >= numElements) return;
    KeyType k[4];
    for (int c = 0; c < 4; ++c)
        k[c] = key[conn.c[c][e]];
    faces[4 * e + 0] = sortedTriangle(k[1], k[2], k[3]);
    faces[4 * e + 1] = sortedTriangle(k[0], k[2], k[3]);
    faces[4 * e + 2] = sortedTriangle(k[0], k[1], k[3]);
    faces[4 * e + 3] = sortedTriangle(k[0], k[1], k[2]);
}

template<typename KeyType>
__device__ inline bool tetMidpoint(const SplitEdge<KeyType>* edges, size_t numEdges, KeyType a, KeyType b, KeyType& m)
{
    const SplitEdge<KeyType> q{a < b ? a : b, a < b ? b : a, 0};
    const SplitEdge<KeyType>* it = thrust::lower_bound(thrust::seq, edges, edges + numEdges, q, SplitEdgeLess<KeyType>{});
    if (it == edges + numEdges || it->a != q.a || it->b != q.b) return false;
    m = it->m;
    return true;
}

// Bit b of mask[e]: face b of own element e is split. bad counts split faces that another local element also
// has as a face (then neither side would be refined).
template<typename KeyType>
__global__ void tetSplitFaceMaskKernel(TetCorners<KeyType> conn, size_t first, size_t own, const KeyType* key,
                                       const SplitEdge<KeyType>* edges, size_t numEdges,
                                       const Triangle<KeyType>* faces, size_t numFaces, uint8_t* mask,
                                       unsigned long long* bad)
{
    const size_t t = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (t >= own) return;
    const size_t e = first + t;
    KeyType k[4];
    for (int c = 0; c < 4; ++c)
        k[c] = key[conn.c[c][e]];
    const TriangleLess<KeyType> less;
    auto contains = [&](const Triangle<KeyType>& f) {
        return thrust::binary_search(thrust::seq, faces, faces + numFaces, f, less);
    };
    unsigned bits = 0;
    for (int b = 0; b < 4; ++b)
    {
        KeyType x[3];
        for (int c = 0, j = 0; c < 4; ++c)
            if (c != b) x[j++] = k[c];
        KeyType m01, m02, m12;
        if (!tetMidpoint(edges, numEdges, x[0], x[1], m01) || !tetMidpoint(edges, numEdges, x[0], x[2], m02) ||
            !tetMidpoint(edges, numEdges, x[1], x[2], m12))
            continue;
        if (!contains(sortedTriangle(x[0], m01, m02)) && !contains(sortedTriangle(x[1], m01, m12)) &&
            !contains(sortedTriangle(x[2], m02, m12)) && !contains(sortedTriangle(m01, m12, m02)))
            continue;
        bits |= 1u << b;
        const Triangle<KeyType> coarse = sortedTriangle(x[0], x[1], x[2]);
        const Triangle<KeyType>* lo    = thrust::lower_bound(thrust::seq, faces, faces + numFaces, coarse, less);
        const Triangle<KeyType>* hi    = thrust::upper_bound(thrust::seq, faces, faces + numFaces, coarse, less);
        if (hi - lo != 1) atomicAdd(bad, 1ull);
    }
    mask[e] = uint8_t(bits);
}

// One byte per element slot: the split faces of the own tets, 0 for the halo ones. Aborts collectively if a
// split face is shared by two local elements.
template<typename KeyType, typename RealType>
thrust::device_vector<uint8_t> splitFaceMask(const ElementDomain<TetTag, RealType, KeyType, cstone::execution::Gpu>& domain)
{
    const size_t numElements = domain.getElementCount(), first = domain.startIndex(),
                 own = domain.localElementCount();
    thrust::device_vector<uint8_t> mask(numElements, 0);

    const auto& records  = domain.refinement_constraints();
    const size_t numRecs = records.size() / 6;
    thrust::device_vector<size_t> edgeRecs(numRecs);
    const size_t numEdgeRecs = thrust::copy_if(thrust::device, thrust::counting_iterator<size_t>(0),
                                               thrust::counting_iterator<size_t>(numRecs), edgeRecs.begin(),
                                               SplitEdgeRecord<KeyType>{records.data()}) -
                               edgeRecs.begin();
    thrust::device_vector<SplitEdge<KeyType>> edges(numEdgeRecs);
    thrust::transform(thrust::device, edgeRecs.begin(), edgeRecs.begin() + numEdgeRecs, edges.begin(),
                      SplitEdgeOf<KeyType>{records.data()});
    thrust::sort(thrust::device, edges.begin(), edges.end(), SplitEdgeLess<KeyType>{});

    const auto& conn = domain.getElementToNodeConnectivity();
    TetCorners<KeyType> c;
    [&]<std::size_t... I>(std::index_sequence<I...>) { ((c.c[I] = std::get<I>(conn).data()), ...); }
    (std::make_index_sequence<4>{});
    const KeyType* key = domain.getLocalToGlobalSfcMap().data();
    thrust::device_vector<Triangle<KeyType>> faces(4 * numElements);
    if (numElements > 0)
        tetFacesKernel<KeyType><<<unsigned((numElements + 255) / 256), 256>>>(c, numElements, key,
                                                                               thrust::raw_pointer_cast(faces.data()));
    cudaCheckError();
    thrust::sort(thrust::device, faces.begin(), faces.end(), TriangleLess<KeyType>{});

    thrust::device_vector<unsigned long long> bad(1, 0);
    if (own > 0)
        tetSplitFaceMaskKernel<KeyType><<<unsigned((own + 255) / 256), 256>>>(
            c, first, own, key, thrust::raw_pointer_cast(edges.data()), edges.size(),
            thrust::raw_pointer_cast(faces.data()), faces.size(), thrust::raw_pointer_cast(mask.data()),
            thrust::raw_pointer_cast(bad.data()));
    cudaCheckError();
    long long shared = (long long)bad[0];
    MPI_Allreduce(MPI_IN_PLACE, &shared, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
    if (shared)
    {
        if (domain.rank() == 0)
            std::fprintf(stderr, "splitFaceMask: %lld split tet faces are shared by two local elements\n", shared);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    return mask;
}

} // namespace fem
} // namespace mars
