#pragma once
#include "mars_q21_projection.hpp"
#ifdef __CUDACC__
#include "mars_ho_dof_handler_gpu.hpp"
#include <thrust/device_vector.h>
#include <climits>

namespace mars::fem::q21
{
template<class V>
auto device_data(V& v)
{
    return thrust::raw_pointer_cast(v.data());
}

static __global__ void corner_info(int n, const uint64_t* sfc, const uint8_t* owned, int rank, long* gid, int* owners)
{
    const int i = blockDim.x * blockIdx.x + threadIdx.x;
    if (i < n)
    {
        gid[i]    = static_cast<long>(sfc[i]);
        owners[i] = owned[i] ? rank : -1;
    }
}
static __global__ void
mark_peers(int n, const int* ids, const int* offsets, const int* peers, int np, int* owners, int* shared)
{
    const int i = blockDim.x * blockIdx.x + threadIdx.x;
    if (i >= n) return;
    if (owners)
    {
        int lo = 0, hi = np;
        while (lo < hi)
        {
            const int mid = (lo + hi) / 2;
            if (offsets[mid + 1] <= i)
                lo = mid + 1;
            else
                hi = mid;
        }
        owners[ids[i]] = peers[lo];
    }
    atomicExch(shared + ids[i], 1);
}
static __global__ void q1_connectivity(int ne, const int* v, int* p)
{
    const int k = blockDim.x * blockIdx.x + threadIdx.x;
    if (k < 8 * ne) p[k] = v[27 * (k / 8) + corner(k % 8)];
}

// SFC mesh owners relay all holders. Only ranks with an incident owned cell
// may own a solver unknown. Keep the mesh numbering for geometry lookups.
static __global__ void mark_used(int ne,const uint64_t* column,int* used)
{
    const int i=blockDim.x*blockIdx.x+threadIdx.x;
    if (i<ne) atomicExch(used+column[i],1);
}
static __global__ void compact_vertices(int n,const int* offsets,const long* gid,const uint8_t* flags,
                                       long* keys,uint8_t* compact_flags,int* original)
{
    const int i=blockDim.x*blockIdx.x+threadIdx.x;
    if (i<n && offsets[i]!=offsets[i+1]) {
        const int j=offsets[i];
        keys[j]=gid[i];
        compact_flags[j]=flags[i];
        original[j]=i;
    }
}
static __global__ void compact_column(int ne,const uint64_t* column,const int* offsets,uint64_t* compact)
{
    const int i=blockDim.x*blockIdx.x+threadIdx.x;
    if (i<ne) compact[i]=offsets[column[i]];
}
static __global__ void claim_vertices(int m,const uint8_t* boundary,int* shared)
{
    const int i=blockDim.x*blockIdx.x+threadIdx.x;
    if (i<m) shared[i]=boundary[i] ? 1 : 0;
}

// A fixed, conforming Hex8 domain. Q2 extends the
// existing corner IDs, so Q1 can reuse the prefix of the same key table.
class Space
{
    thrust::device_vector<int> d_v, d_p, d_owner, d_mesh_corner;
    template<class Domain, std::size_t... I>
    void build(Domain& domain, int rank, int ranks, std::index_sequence<I...>)
    {
        auto& topo                = domain.getNodeHaloTopology();
        const auto& conn          = domain.getElementToNodeConnectivity();
        const uint64_t* columns[] = {device_data(std::get<I>(conn))...};
        const auto& peers         = topo.peers_;
        const int nr              = topo.recvOffsets_.empty() ? 0 : topo.recvOffsets_.back();
        const int ns              = topo.sendOffsets_.empty() ? 0 : topo.sendOffsets_.back();
        thrust::device_vector<long> gid(m);
        thrust::device_vector<int> owner(m), elements(ne, rank);
        thrust::device_vector<int> flags(m, 0);
        thrust::device_vector<uint8_t> shared(m);
        thrust::device_vector<int> offsets(topo.recvOffsets_.begin(), topo.recvOffsets_.end()),
            peer_ids(peers.begin(), peers.end());
        corner_info<<<(m + 127) / 128, 128>>>(m, device_data(domain.getLocalToGlobalSfcMap()),
                                              device_data(domain.getNodeOwnershipMap()), rank, device_data(gid),
                                              device_data(owner));
        check(cudaGetLastError());
        if (nr)
            mark_peers<<<(nr + 127) / 128, 128>>>(nr, device_data(topo.recvNodeIds_), device_data(offsets),
                                                  device_data(peer_ids), peers.size(), device_data(owner),
                                                  device_data(flags));
        check(cudaGetLastError());
        if (ns)
            mark_peers<<<(ns + 127) / 128, 128>>>(ns, device_data(topo.sendNodeIds_), nullptr, nullptr, 0, nullptr,
                                                  device_data(flags));
        check(cudaGetLastError());
        thrust::copy(flags.begin(), flags.end(), shared.begin());
        const int mesh_nodes=m;
        const bool sfc=ranks>1 && domain.sfcOwnership();
        thrust::device_vector<uint64_t> compact;
        thrust::device_vector<long> keys;
        thrust::device_vector<uint8_t> boundary;
        if (sfc)
        {
            thrust::device_vector<int> offsets(m+1,0);
            for (int c=0;c<8;++c)
                mark_used<<<(ne+255)/256,256>>>(ne,columns[c]+domain.startIndex(),device_data(offsets));
            check(cudaGetLastError());
            thrust::exclusive_scan(offsets.begin(),offsets.end(),offsets.begin());
            int active=0;
            check(cudaMemcpy(&active,device_data(offsets)+m,sizeof(int),cudaMemcpyDeviceToHost));
            require(active>0 && active<=m,"invalid active corner count");
            keys.resize(active); boundary.resize(active); d_mesh_corner.resize(active);
            compact_vertices<<<(m+255)/256,256>>>(m,device_data(offsets),device_data(gid),device_data(shared),
                device_data(keys),device_data(boundary),device_data(d_mesh_corner));
            check(cudaGetLastError());
            compact.resize(8*ne);
            for (int c=0;c<8;++c)
            {
                auto* col=device_data(compact)+c*ne;
                compact_column<<<(ne+255)/256,256>>>(ne,columns[c]+domain.startIndex(),device_data(offsets),col);
                columns[c]=col;
            }
            check(cudaGetLastError());
            m=active;
            thrust::fill(owner.begin(),owner.end(),rank);
        }
        HODofHandler dof;
        HoOwnershipDeviceData d;
        buildDistributedDofs<uint64_t>(dof, columns, sfc ? 0 : domain.startIndex(), ne, m, 2, sfc ? device_data(keys) : device_data(gid),
                                       device_data(owner), sfc ? device_data(boundary) : device_data(shared), device_data(elements), rank, &d, false);
        check(cudaGetLastError());
        require(d.numDof > 0 && d.numDof < INT_MAX / (3 * (restart + 1)), "Q2 workspace too large");
        n = int(d.numDof);
        if (ranks > 1)
        {
            auto kind = device_data(d.dofKind), g0 = device_data(d.dofG0), g1 = device_data(d.dofG1),
                 g2 = device_data(d.dofG2), g3 = device_data(d.dofG3);
            auto pos = device_data(d.dofPos), own = device_data(d.dofOwner);
            std::vector<int> holders;
            if (sfc)
            {
                // Expand the SFC owner star once. Every corner now has the complete
                // send list, even if the mesh owner has no active solver slot.
                direct::Plan star(topo,mesh_nodes,rank,1,device_data(topo.sendNodeIds_),
                                  device_data(topo.recvNodeIds_),nullptr);
                holders=star.neighbours();
                claim_vertices<<<(m+255)/256,256>>>(m,device_data(d.dofBoundary),device_data(d.dofShared));
                check(cudaGetLastError());
                const auto ids=star.shared().ids;
                resolveHoDofOwnershipTargeted(n,kind,g0,g1,g2,g3,pos,device_data(d.dofShared),own,rank,holders,
                    device_data(gid),device_data(owner),mesh_nodes,ids,star.offsets(),ids,star.offsets());
            }
            else resolveHoDofOwnershipTargeted(n, kind, g0, g1, g2, g3, pos, device_data(d.dofShared), own, rank, peers,
                                          device_data(gid), device_data(owner), m, device_data(topo.recvNodeIds_),
                                          topo.recvOffsets_, device_data(topo.sendNodeIds_), topo.sendOffsets_);
            halo.velocity.buildDevice(n, kind, g0, g1, g2, g3, pos, own, device_data(d.dofBoundary), rank, sfc ? holders : peers,
                                      false);
            halo.pressure.buildDevice(m, kind, g0, g1, g2, g3, pos, own, device_data(d.dofBoundary), rank, sfc ? holders : peers,
                                      false);
            check(cudaGetLastError());
        }
        d_owner = std::move(d.dofOwner);
        d_v     = std::move(d.elemDof);
        d_p.resize(8 * ne);
        q1_connectivity<<<(8 * ne + 127) / 128, 128>>>(ne, device_data(d_v), device_data(d_p));
        check(cudaGetLastError());
        halo.corners = m;
        halo.owned   = {device_data(d_owner), rank, n};
    }

public:
    int ne, n = 0, m;
    OwnerExchange halo;
    template<class Domain>
    Space(Domain& domain, int rank, int ranks)
        : ne(0)
        , m(0)
        , halo({nullptr, rank, 0}, 0)
    {
        domain.getNodeOwnershipMap();
        const size_t count = domain.endIndex() - domain.startIndex();
        require(count > 0 && count < INT_MAX / (18 * 54) && domain.getNodeCount() < INT_MAX / (3 * (restart + 1)),
                "invalid local Q2 mesh size");
        m  = int(domain.getNodeCount());
        ne = int(count);
        build(domain, rank, ranks, std::make_index_sequence<8>{});
    }
    const int* mesh_corners() const { return d_mesh_corner.size() ? device_data(d_mesh_corner) : nullptr; }
    const int* velocity_ids() const { return device_data(d_v); }
    const int* pressure_ids() const { return device_data(d_p); }
};
} // namespace mars::fem::q21
#endif
