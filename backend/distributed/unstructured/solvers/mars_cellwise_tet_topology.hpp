#pragma once

#include <thrust/binary_search.h>
#include <thrust/device_vector.h>
#include <thrust/functional.h>
#include <thrust/gather.h>
#include <thrust/iterator/counting_iterator.h>
#include <thrust/iterator/permutation_iterator.h>
#include <thrust/iterator/transform_iterator.h>
#include <thrust/sequence.h>
#include <thrust/sort.h>
#include <thrust/transform.h>
#include <thrust/unique.h>

#include <limits>
#include <stdexcept>

namespace mars::cellwise
{

struct TetDssStars
{
    thrust::device_vector<int> offsets, entries;
};

// elem_dof is the barycentric Galerkin numbering from HoTetOwnershipDeviceData.
// Number owned tets first, then the ghost tets incident to their nodes, in the
// same order as the exchanged values. elem_dof itself is the kernel's row table.
template<class GlobalId>
TetDssStars buildTetDssStars(const thrust::device_vector<int>& elem_dof,
                             const thrust::device_vector<GlobalId>& element_ids,
                             int nodes_per_tet,
                             long num_dof)
{
    constexpr int limit = std::numeric_limits<int>::max();
    if (nodes_per_tet <= 0 || element_ids.size() > static_cast<size_t>(limit / nodes_per_tet) ||
        elem_dof.size() != element_ids.size() * nodes_per_tet || num_dof < 0 || num_dof >= limit ||
        static_cast<size_t>(num_dof) > elem_dof.size())
        throw std::invalid_argument("invalid tetrahedral DSS table dimensions");

    TetDssStars stars;
    stars.offsets.resize(num_dof + 1, 0);
    stars.entries.resize(elem_dof.size());
    if (elem_dof.empty()) return stars;

    using namespace thrust::placeholders;
    auto first = thrust::make_counting_iterator(0);
    thrust::device_vector<int> rows(elem_dof.size());
    {
        thrust::device_vector<GlobalId> ids = element_ids;
        thrust::device_vector<int> order(ids.size());
        thrust::sequence(order.begin(), order.end());
        thrust::sort_by_key(ids.begin(), ids.end(), order.begin());
        if (thrust::unique(ids.begin(), ids.end()) != ids.end())
            throw std::invalid_argument("duplicate element in tetrahedral DSS halo");

        // Visit the copies in global element order before grouping by node.
        auto element = thrust::make_permutation_iterator(order.begin(),
                                                         thrust::make_transform_iterator(first, _1 / nodes_per_tet));
        auto node    = thrust::make_transform_iterator(first, _1 % nodes_per_tet);
        thrust::transform(element, element + elem_dof.size(), node, stars.entries.begin(), _1 * nodes_per_tet + _2);
    }
    thrust::gather(stars.entries.begin(), stars.entries.end(), elem_dof.begin(), rows.begin());
    thrust::stable_sort_by_key(rows.begin(), rows.end(), stars.entries.begin());
    if (rows.front() < 0 || rows.back() >= num_dof)
        throw std::invalid_argument("tetrahedral DSS row outside the nodal numbering");
    thrust::lower_bound(rows.begin(), rows.end(), first, first + stars.offsets.size(), stars.offsets.begin());
    return stars;
}

} // namespace mars::cellwise
