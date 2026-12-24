#pragma once

#include "../domain.hpp"
#include "../utils/mars_domain_utils.hpp"
#include <thrust/execution_policy.h>
#include <thrust/for_each.h>
#include <thrust/functional.h>
#include <thrust/iterator/counting_iterator.h>
#include <thrust/transform_reduce.h>
#include <stdexcept>
#include <vector>
#include <climits>
#include <mpi.h>

namespace mars::fem
{
// The mesh reader supplies sparse local node lists. Keep ownership, DOF maps,
// masks and targets on the device, including targets on ghost nodes.
class ProjectionBoundary
{
    enum : unsigned { Wall = 1, Inlet = 2, Extra = 4, Outlet = 8 };
    cstone::DeviceVector<unsigned> d_sides;
    cstone::DeviceVector<int> d_outlets;

    template<class T>
    static void upload(const std::vector<T>& list, cstone::DeviceVector<T>& device)
    {
        device.resize(list.size());
        if (!list.empty())
            cudaCheckCall(cudaMemcpy(device.data(), list.data(), list.size() * sizeof(T), cudaMemcpyHostToDevice));
    }

public:
    void mark(const std::vector<int>& list, unsigned flag, cstone::DeviceVector<int>& indices, int* last = nullptr)
    {
        if (list.empty()) return;
        upload(list, indices);
        auto* sides = d_sides.data();
        const auto* nodes = indices.data();
        const size_t n = d_sides.size();
        auto first = thrust::counting_iterator<size_t>(0);
        thrust::for_each(thrust::device, first, first + list.size(), [=] __device__(size_t k) {
            int i = nodes[k];
            if (i < 0 || size_t(i) >= n) return;
            atomicOr(sides + i, flag);
            if (last) atomicMax(last + i, int(k));
        });
    }

    template<class S>
    void velocity(S& s, const uint8_t* owned, bool freeOpenings)
    {
        using Real = decltype(s.Uinf);
        d_sides.resize(s.nodeCount);
        if (s.nodeCount) cudaCheckCall(cudaMemset(d_sides.data(), 0, s.nodeCount * sizeof(unsigned)));
        cstone::DeviceVector<int> d_list, d_last;
        cstone::DeviceVector<Real> d_x, d_y, d_z;
        if constexpr (requires { s.inletDirXPerNode; })
        {
            const auto count = s.inletNodes.size();
            if (!freeOpenings && count && count == s.inletDirXPerNode.size() &&
                count == s.inletDirYPerNode.size() && count == s.inletDirZPerNode.size())
            {
                upload(s.inletDirXPerNode, d_x);
                upload(s.inletDirYPerNode, d_y);
                upload(s.inletDirZPerNode, d_z);
                d_last.resize(s.nodeCount);
                if (s.nodeCount) cudaCheckCall(cudaMemset(d_last.data(), 0, s.nodeCount * sizeof(int)));
            }
        }
        mark(s.wallNodes, Wall, d_list);
        mark(s.inletNodes, Inlet, d_list, d_last.size() ? d_last.data() : nullptr);
        mark(s.extraNodes, Extra, d_list);
        mark(s.outletNodes, Outlet, d_outlets);

        const auto* sides = d_sides.data();
        const auto* last = d_last.size() ? d_last.data() : nullptr;
        const Real *x = d_x.data(), *y = d_y.data(), *z = d_z.data();
        const Real inlet = s.Uinf, outlet = s.outletU;
        const Real ix = s.inletDirX, iy = s.inletDirY, iz = s.inletDirZ;
        const Real ox = s.outletDirX, oy = s.outletDirY, oz = s.outletDirZ;
        Real *u = s.d_uTarget.data(), *v = s.d_vTarget.data(), *w = s.d_wTarget.data();
        auto* mask = s.d_isBdryDof.data();
        const int* dof = s.d_node_to_dof.data();
        const int rows = s.numOwnedDofs;
        auto first = thrust::counting_iterator<size_t>(0);
        thrust::for_each(thrust::device, first, first + s.nodeCount, [=] __device__(size_t i) {
            // Preserve the driver's last-write precedence at edges and corners.
            unsigned flags = sides[i];
            u[i] = v[i] = w[i] = 0;
            if (!freeOpenings && (flags & Outlet) && outlet > 0)
            {
                u[i] = outlet * ox;
                v[i] = outlet * oy;
                w[i] = outlet * oz;
            }
            else if (flags & Extra) u[i] = inlet;
            else if (!freeOpenings && (flags & Inlet))
            {
                u[i] = inlet * (last ? x[last[i]] : ix);
                v[i] = inlet * (last ? y[last[i]] : iy);
                w[i] = inlet * (last ? z[last[i]] : iz);
            }
            else if (!(flags & Wall)) return;
            if (owned[i] == 1 && dof[i] >= 0 && dof[i] < rows) mask[dof[i]] = 1;
        });
    }

    // With prescribed velocity on both ends, use the first valid outlet in
    // input order. A pure Neumann problem instead needs a non-opening node.
    template<class S>
    void pressure(S& s, const uint8_t* owned, bool singlePin, bool neumann, bool average)
    {
        using Real = decltype(s.Uinf);
        auto* mask = s.d_isPressureBdryDof.data();
        const int rows = s.numOwnedDofs;
        const size_t n = s.nodeCount;
        const auto* sides = d_sides.data();
        const int* dof = s.d_node_to_dof.data();
        const int* outlets = d_outlets.data();
        int pin = -1;
        if (singlePin || neumann)
        {
            auto first = thrust::counting_iterator<size_t>(0);
            size_t length = neumann ? n : d_outlets.size();
            auto candidate = thrust::transform_reduce(thrust::device, first, first + length,
                [=] __device__(size_t k) -> unsigned long long {
                    size_t i = neumann ? k : size_t(outlets[k]);
                    if (i >= n || owned[i] != 1 || dof[i] < 0 || dof[i] >= rows ||
                        (neumann && (sides[i] & (Inlet | Outlet)))) return ULLONG_MAX;
                    return (static_cast<unsigned long long>(k) << 32) | unsigned(dof[i]);
                }, ULLONG_MAX, thrust::minimum<unsigned long long>());
            int rank = candidate == ULLONG_MAX ? s.numRanks : s.rank;
            MPI_Allreduce(MPI_IN_PLACE, &rank, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
            if (rank >= s.numRanks) throw std::invalid_argument("No eligible pressure reference node");
            if (rank == s.rank) pin = int(candidate & 0xffffffffu);
            if constexpr (requires { s.pressurePinInteriorDof; })
            {
                s.pressurePinRank = rank;
                s.pressurePinDof = pin;
                if (neumann) s.pressurePinInteriorDof = pin;
            }
        }

        Real drop = 0;
        Real* target = nullptr;
        uint8_t* opening = nullptr;
        if constexpr (requires { s.pumpDp; })
        {
            if (s.pumpDp > 0)
            {
                drop = s.pumpDp;
                s.d_isOpenFaceNode.resize(n);
                s.d_pPhiTargetDof.resize(rows);
                opening = s.d_isOpenFaceNode.data();
                target = s.d_pPhiTargetDof.data();
                if (rows) cudaCheckCall(cudaMemset(target, 0, rows * sizeof(Real)));
            }
        }
        auto first = thrust::counting_iterator<size_t>(0);
        thrust::for_each(thrust::device, first, first + n, [=] __device__(size_t i) {
            unsigned flags = sides[i];
            if (opening) opening[i] = (flags & (Inlet | Outlet)) != 0;
            int row = dof[i];
            if (owned[i] != 1 || row < 0 || row >= rows) return;
            if (singlePin && row == pin) mask[row] = 1;
            if (!singlePin && !neumann && !average && (flags & Outlet)) mask[row] = 1;
            if (target && (flags & Inlet))
            {
                mask[row] = 1;
                target[row] = drop;
            }
        });
        if constexpr (requires { s.pumpDp; })
            if (drop > 0) s.d_pPhiTargetDofBase = s.d_pPhiTargetDof;
    }

    template<class Real>
    void seedPressure(Real* pressure, const uint8_t* owned, Real head) const
    {
        const auto* sides = d_sides.data();
        auto first = thrust::counting_iterator<size_t>(0);
        thrust::for_each(thrust::device, first, first + d_sides.size(), [=] __device__(size_t i) {
            pressure[i] = owned[i] == 1 && (sides[i] & Inlet) && !(sides[i] & Outlet) ? head : Real(0);
        });
    }

    template<class Real>
    static void slip(const std::vector<int>& nodes, cstone::DeviceVector<Real>& proxy)
    {
        cstone::DeviceVector<int> d_nodes;
        upload(nodes, d_nodes);
        const int* indices = d_nodes.data();
        Real* values = proxy.data();
        const size_t n = proxy.size();
        auto first = thrust::counting_iterator<size_t>(0);
        thrust::for_each(thrust::device, first, first + nodes.size(), [=] __device__(size_t k) {
            int i = indices[k];
            if (i >= 0 && size_t(i) < n) atomicAdd(values + i, Real(1));
        });
    }
};
} // namespace mars::fem
