#pragma once
#include "mesh.hpp"
#include "../mars_ho_halo.hpp"
#include <climits>
#include <memory>
#include <type_traits>
#ifdef __CUDACC__
#include <thrust/execution_policy.h>
#include <thrust/sort.h>
#define MARS_Q21_HD __host__ __device__ inline
#else
#define MARS_Q21_HD inline
#endif

namespace mars::fem::q21::direct
{
// Fixed mesh. At shared node i every rank needs sum_r x[r,i] in each component.
// Only the transport of these partial sums changes. Dot products still use owners.
using Map = HoHalo<double>;
inline const int* sending(const Map& h)
{
#ifdef __CUDACC__
    return h.d_sendDof_;
#else
    return h.sendDof_.data();
#endif
}
inline const int* receiving(const Map& h)
{
#ifdef __CUDACC__
    return h.d_recvDof_;
#else
    return h.recvDof_.data();
#endif
}
inline int room(long long count)
{
    require(count >= 0 && count < INT_MAX - 128, "invalid halo size");
    return std::max(1, int(count));
}
struct Messages
{
    std::vector<int> peer, send, recv;
    mutable std::vector<MPI_Request> request;
    mutable int pending = 0;
    Messages(const std::vector<int>& p, const std::vector<int>& a, const std::vector<int>& b)
        : peer(p)
        , send(a)
        , recv(b)
        , request(2 * p.size())
    {
        require(send.size() == p.size() + 1 && recv.size() == send.size() && send[0] == 0 && recv[0] == 0,
                "peer offsets");
    }
    template<class T>
    void post(T* src, T* dst, int width, int tag) const
    {
        static_assert(std::is_same_v<T, double> || std::is_same_v<T, int>);
        const auto type = std::is_same_v<T, double> ? MPI_DOUBLE : MPI_INT;
        require(!pending, "halo transfer already in flight");
        int k = 0;
#ifdef __CUDACC__
        check(cudaStreamSynchronize(0));
#endif
        for (size_t j = 0; j < peer.size(); ++j)
        {
            int m = width * (recv[j + 1] - recv[j]);
            if (m)
                require(MPI_Irecv(dst + width * recv[j], m, type, peer[j], tag, MPI_COMM_WORLD, &request[k++]) ==
                            MPI_SUCCESS,
                        "post halo receive");
        }
        for (size_t j = 0; j < peer.size(); ++j)
        {
            int m = width * (send[j + 1] - send[j]);
            if (m)
                require(MPI_Isend(src + width * send[j], m, type, peer[j], tag, MPI_COMM_WORLD, &request[k++]) ==
                            MPI_SUCCESS,
                        "post halo send");
        }
        pending = k;
    }
    void wait() const
    {
        if (pending)
            require(MPI_Waitall(pending, request.data(), MPI_STATUSES_IGNORE) == MPI_SUCCESS, "wait for neighbours");
        pending = 0;
    }
};
MARS_Q21_KERNEL void pack_fields(int count, const int* ids, int stride, int nc, const double* x, double* buf)
{
    MARS_Q21_LOOP(i, count)
    for (int j = 0; j < nc; ++j)
        buf[nc * i + j] = x[ids[i] + j * stride];
}
// For a shared point the owner lists all holders once, using the existing
// Cornerstone-based Q2/Q1 map. A ghost can then exchange with other ghosts too.
struct Slot
{
    int peer, owner, key, local;
    MARS_Q21_HD bool operator<(const Slot& b) const
    {
        if (peer != b.peer) return peer < b.peer;
        return owner == b.owner ? key < b.key : owner < b.owner;
    }
};
struct Term
{
    int local, peer, slot;
    MARS_Q21_HD bool operator<(const Term& b) const { return local == b.local ? peer < b.peer : local < b.local; }
};
struct Range
{
    int rank, begin;
};
struct Ends
{
    const int *peer, *offsets;
    int count;
    MARS_Q21_HD int operator()(int i) const
    {
        int l = 0, h = count;
        while (l < h)
        {
            int mid = (l + h) / 2;
            if (offsets[mid + 1] <= i)
                l = mid + 1;
            else
                h = mid;
        }
        return peer[l];
    }
};
MARS_Q21_KERNEL void list_sharers(int ns, const int* ids, Ends targets, int* heads, int* next, int* ranks)
{
    MARS_Q21_LOOP(i, ns)
    {
        ranks[i] = targets(i);
#ifdef __CUDACC__
        next[i] = atomicExch(heads + ids[i], i);
#else
        next[i]       = heads[ids[i]];
        heads[ids[i]] = i;
#endif
    }
}
MARS_Q21_KERNEL void multiplicity(int ns, const int* ids, const int* heads, const int* next, int* max_ghosts)
{
    MARS_Q21_LOOP(i, ns) if (heads[ids[i]] == i)
    {
        int m = 0;
        for (int j = i; j >= 0; j = next[j])
            ++m;
#ifdef __CUDACC__
        atomicMax(max_ghosts, m);
#else
        *max_ghosts = std::max(*max_ghosts, m);
#endif
    }
}
MARS_Q21_KERNEL void owner_plan(int ns,
                                const int* ids,
                                const int* heads,
                                const int* next,
                                const int* peers,
                                int me,
                                int width,
                                int* meta,
                                Slot* slots)
{
    MARS_Q21_LOOP(i, ns)
    {
        const int node = ids[i];
        slots[i]       = Slot{peers[i], me, node, node};
        int* row       = meta + width * i;
        int k          = 0;
        row[k++]       = node;
        for (int j = heads[node]; j >= 0; j = next[j])
            if (j != i) row[k++] = peers[j];
        while (k < width)
            row[k++] = -1;
    }
}
MARS_Q21_KERNEL void ghost_plan(int ng, const int* ids, Ends source, int width, const int* meta, Slot* slots)
{
    MARS_Q21_LOOP(i, ng)
    {
        int who = source(i);
        for (int j = 0; j < width; j++)
        {
            int other            = j ? meta[i * width + j] : who;
            slots[i * width + j] = Slot{other < 0 ? INT_MAX : other, who, meta[i * width], ids[i]};
        }
    }
}
MARS_Q21_KERNEL void group_slots(int n, const Slot* slots, Range* starts, int* count, int* ids, Term* terms)
{
    MARS_Q21_LOOP(i, n)
    {
        const Slot s = slots[i];
        if (!i || slots[i - 1].peer != s.peer)
        {
#ifdef __CUDACC__
            int k = atomicAdd(count, 1);
#else
            int k = (*count)++;
#endif
            starts[k] = Range{s.peer, i};
        }
        ids[i]   = s.local;
        terms[i] = Term{s.local, s.peer, i};
    }
}
// Insert this rank's contribution in the same order on every copy. One
// writer per shared node avoids atomics and inconsistent roundoff at edges.
MARS_Q21_KERNEL void ordered_sum(int n, const Term* terms, int me, int stride, int nc, const double* buf, double* x)
{
    MARS_Q21_LOOP(i, n)
    {
        int id = terms[i].local;
        if (i && terms[i - 1].local == id) continue;
        for (int c = 0; c < nc; ++c)
        {
            double a = 0.;
            int j    = i;
            while (j < n && terms[j].local == id && terms[j].peer < me)
            {
                a += buf[nc * terms[j].slot + c];
                ++j;
            }
            a += x[c * stride + id];
            while (j < n && terms[j].local == id)
            {
                a += buf[nc * terms[j].slot + c];
                ++j;
            }
            x[c * stride + id] = a;
        }
    }
}
template<class T>
void sort_plan(T* x, int n)
{
    if (n < 2) return;
#ifdef __CUDACC__
    thrust::sort(thrust::device, x, x + n);
    check(cudaGetLastError());
#else
    std::sort(x, x + n);
#endif
}
class Plan
{
    int rank, stride, max_fields, count = 0;
    std::unique_ptr<Buffer<int>> ids;
    std::unique_ptr<Buffer<Term>> terms;
    std::unique_ptr<Messages> comm;
    std::unique_ptr<Buffer<>> src, dst;
    mutable double* active = nullptr;
    mutable int fields     = 0;

public:
    Plan(const Map& h, int n, int me, int nc)
        : rank(me)
        , stride(n)
        , max_fields(nc)
    {
        require(n > 0 && (nc == 1 || nc == 3) && n <= INT_MAX / nc, "invalid local halo stride");
        const int ns = h.sendOffsets_.back(), ng = h.recvOffsets_.back(), np = int(h.peers_.size());
        Messages halo(h.peers_, h.sendOffsets_, h.recvOffsets_);
        Buffer<int> peers(room(np)), so(np + 1), ro(np + 1);
        if (np) peers.put(h.peers_.data());
        so.put(h.sendOffsets_.data());
        ro.put(h.recvOffsets_.data());
        Ends targets{peers.p, so.p, np}, source{peers.p, ro.p, np};
        Buffer<int> heads(n), next(room(ns)), remote(room(ns)), counter(1);
        int zero_count = 0;
        counter.put(&zero_count);
#ifdef __CUDACC__
        check(cudaMemset(heads.p, 0xff, n * sizeof(int)));
#else
        std::fill_n(heads.p, n, -1);
#endif
        if (ns)
        {
            MARS_Q21_RUN(list_sharers, ns, ns, sending(h), targets, heads.p, next.p, remote.p);
            MARS_Q21_RUN(multiplicity, ns, ns, sending(h), heads.p, next.p, counter.p);
        }
        int width = counter.read()[0];
        require(MPI_Allreduce(MPI_IN_PLACE, &width, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD) == MPI_SUCCESS, "plan width");
        if (!width || (!ns && !ng)) return;
        const int cap = room(ns + 1LL * ng * width);
        Buffer<Slot> slots(cap);
        Buffer<int> from_owner(room(1LL * ns * width)), to_ghost(room(1LL * ng * width));
        if (ns)
            MARS_Q21_RUN(owner_plan, ns, ns, sending(h), heads.p, next.p, remote.p, me, width, from_owner.p, slots.p);
        halo.post(from_owner.p, to_ghost.p, width, 20212);
        halo.wait();
        if (ng) MARS_Q21_RUN(ghost_plan, ng, ng, receiving(h), source, width, to_ghost.p, slots.p + ns);
        // Both directions use the same (owner rank, owner's local number) ordering.
        sort_plan(slots.p, cap);
        ids   = std::make_unique<Buffer<int>>(cap);
        terms = std::make_unique<Buffer<Term>>(cap);
        Buffer<Range> starts(cap);
        counter.put(&zero_count);
        MARS_Q21_RUN(group_slots, cap, cap, slots.p, starts.p, counter.p, ids->p, terms->p);
        int npair = counter.read()[0];
        require(npair > 0 && npair <= cap, "bad direct peer count");
        // Host MPI needs just the peer list and offsets, never the node numbers.
        std::vector<Range> summary(npair);
#ifdef __CUDACC__
        check(cudaMemcpy(summary.data(), starts.p, npair * sizeof(Range), cudaMemcpyDeviceToHost));
#else
        std::copy_n(starts.p, npair, summary.begin());
#endif
        std::sort(summary.begin(), summary.end(), [](Range a, Range b) { return a.begin < b.begin; });
        std::vector<int> dest, offsets;
        count = cap;
        for (auto r : summary)
        {
            if (r.rank == INT_MAX)
            {
                count = r.begin;
                break;
            }
            require(r.rank >= 0 && r.rank != me && (dest.empty() || r.rank > dest.back()), "invalid peer");
            dest.push_back(r.rank);
            offsets.push_back(r.begin);
        }
        offsets.push_back(count);
        comm = std::make_unique<Messages>(dest, offsets, offsets);
        sort_plan(terms->p, count);
        src = std::make_unique<Buffer<>>(room(1LL * count * nc));
        dst = std::make_unique<Buffer<>>(room(1LL * count * nc));
    }
    SharedNodes shared() const { return {count, count ? ids->p : nullptr}; }
    void start(double* x, int nc) const
    {
        if (!count) return;
        require(!active && (nc == 1 || nc == max_fields), "invalid or overlapping halo exchange");
        MARS_Q21_RUN(pack_fields, count, count, ids->p, stride, nc, x, src->p);
        comm->post(src->p, dst->p, nc, 20213);
        active = x;
        fields = nc;
    }
    void finish(double* x) const
    {
        if (!count) return;
        require(active == x && x, "halo buffer changed while MPI was in flight");
        comm->wait();
        const int nc = fields;
        active       = nullptr;
        MARS_Q21_RUN(ordered_sum, count, count, terms->p, rank, stride, nc, dst->p, x);
    }
    void sum(double* x, int nc) const
    {
        start(x, nc);
        finish(x);
    }
};
} // namespace mars::fem::q21::direct
#undef MARS_Q21_HD
