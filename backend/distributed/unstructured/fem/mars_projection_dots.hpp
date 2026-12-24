#pragma once

#include "backend/distributed/unstructured/utils/mars_gpu_reduce.hpp"

#include <mpi.h>
#include <thrust/iterator/counting_iterator.h>
#include <cstdint>
#include <type_traits>

namespace mars::fem
{
template<class RealType>
struct ResidualDots
{
    RealType rr, rz;

    __host__ __device__ ResidualDots operator+(const ResidualDots& other) const
    {
        return {rr + other.rr, rz + other.rz};
    }
};

// CG stops on the Euclidean residual but advances with the preconditioned one.
// Both products are ready after Jacobi, so they can share one global sum.
template<class RealType>
ResidualDots<RealType> ownedResidualDots(const RealType* r, const RealType* z, const int* dof,
                                         const uint8_t* ownership, size_t nodes, const int* partner = nullptr)
{
    using Pair = ResidualDots<RealType>;
    const auto local = mars::transformReduce(
        thrust::counting_iterator<size_t>(0), thrust::counting_iterator<size_t>(nodes),
        [r, z, dof, ownership, partner] __device__ (size_t i) -> Pair {
            if (ownership[i] != 1 || dof[i] < 0 || (partner && partner[i] >= 0)) return Pair{};
            return Pair{r[i] * r[i], r[i] * z[i]};
        },
        Pair{}, thrust::plus<Pair>());

    static_assert(std::is_same_v<RealType, double> || std::is_same_v<RealType, float>);
    auto type = std::is_same_v<RealType, double> ? MPI_DOUBLE : MPI_FLOAT;
    RealType sums[2] = {local.rr, local.rz};
    int rc = MPI_Allreduce(MPI_IN_PLACE, sums, 2, type, MPI_SUM, MPI_COMM_WORLD);
    if (rc != MPI_SUCCESS) MPI_Abort(MPI_COMM_WORLD, rc);
    return {sums[0], sums[1]};
}
} // namespace mars::fem
