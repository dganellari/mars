#pragma once

// Which faces of each own Hex8 are split: one coarse face against four finer hexes.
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

} // namespace fem
} // namespace mars
