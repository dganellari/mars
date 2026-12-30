#pragma once
#include "halo.hpp"
#include "momentum_pc.hpp"
#include "../../solvers/mars_cellwise_h_transfer.hpp"

namespace mars::fem::q21
{
// Logical cube only. Compose the Q2 midpoint interpolation and each
// geometric interpolation once, without assembling intermediate grids.
struct CoarseMap
{
    int width, stride, count;
    const int* gid;
    double* table;
    MARS_Q21_DEV int node(int cell, int a) const
    {
        return cell + coord(a, 0, 2) * width * width + coord(a, 1, 2) * width + coord(a, 2, 2);
    }
    MARS_Q21_DEV int locate(int i, int& offset) const
    {
        int base = 0, local = 0;
        for (int d = 0; d < 3; ++d)
        {
            int t = coord(gid[i], d, (width - 1) * stride + 1);
            base  = width * base + t / stride;
            local = stride * local + t % stride;
        }
        offset = 8 * local;
        return base;
    }
};
MARS_Q21_KERNEL void composite_basis(CoarseMap c)
{
    MARS_Q21_LOOP(t, c.stride * c.stride * c.stride)
    {
        double w[8] = {1.};
        for (int step = 1; step < c.stride; step *= 2)
        {
            int child = 0;
            for (int d = 0; d < 3; ++d)
                child = 2 * child + (coord(t, d, c.stride) / step) % 2;
            double out[8] = {};
            for (int a = 0; a < 8; ++a)
                for (int b = 0; b < 8; ++b)
                    out[b] += w[a] * mars::cellwise::h_coarse::weight(child, a, b);
            for (int a = 0; a < 8; ++a)
                w[a] = out[a];
        }
        for (int a = 0; a < 8; ++a)
            c.table[8 * t + a] = w[a];
    }
}
MARS_Q21_DEV int stencil_slot(int a, int b)
{
    return 13 + 9 * (coord(b, 0, 2) - coord(a, 0, 2)) + 3 * (coord(b, 1, 2) - coord(a, 1, 2)) + b % 2 - a % 2;
}
// Each graph edge adds w (P_i-P_j)^T (P_i-P_j). Choose the lower
// endpoint's cell so both interpolation rows fit the same eight corners.
MARS_Q21_KERNEL void coarse_matrix(Mesh m, CoarseMap c, const double* local_mass, const double* panel, double* A)
{
    MARS_Q21_LOOP(k, 54 * m.ne + m.n)
    {
        int i = k, j = -1, d = -1;
        double w;
        if (k < m.n)
        {
            if (m.wall[i] || !local_mass[i]) continue;
            w = local_mass[i];
        }
        else
        {
            int l          = k - m.n;
            const int* ids = m.v + 27 * (l / 54);
            d              = l / 18 % 3;
            int a = l / 9 % 2, b = l / 3 % 3, h = l % 3;
            i = ids[index(3, d, a, b, h)];
            j = ids[index(3, d, a + 1, b, h)];
            if (m.wall[i] && m.wall[j]) continue;
            w = panel[l];
        }
        int offset;
        int cell = c.locate(i, offset);
        for (int a = 0; a < 8; ++a)
        {
            double va = c.table[offset + a];
            if (j >= 0)
            {
                int bit = 1 << (2 - d);
                va = (c.table[offset + (a | bit)] + c.table[offset + (a & ~bit)]) * (a & bit ? -1. : 1.) / c.stride;
            }
            if (!va) continue;
            int row = c.node(cell, a);
            for (int b = 0; b < 8; ++b)
            {
                double vb = c.table[offset + b];
                if (j >= 0)
                {
                    int bit = 1 << (2 - d);
                    vb = (c.table[offset + (b | bit)] + c.table[offset + (b & ~bit)]) * (b & bit ? -1. : 1.) / c.stride;
                }
                if (vb) add(A + 27 * row + stencil_slot(a, b), w * va * vb);
            }
        }
    }
}
MARS_Q21_KERNEL void restrict_rhs(Mesh m, CoarseMap c, const double* scale, const double* r, double* b)
{
    MARS_Q21_LOOP(k, 3 * m.n)
    {
        int i = k % m.n;
        if (m.wall[i] || !scale[i]) continue;
        double t = scale[i] * m.mass[i] * r[k];
        int offset, cell = c.locate(i, offset);
        for (int a = 0; a < 8; ++a)
        {
            double w = c.table[offset + a];
            if (w) add(b + (k / m.n) * c.count + c.node(cell, a), w * t);
        }
    }
}
MARS_Q21_KERNEL void coarse_relax(CoarseMap c, const double* A, const double* b, const double* x, double* out)
{
    MARS_Q21_LOOP(k, 3 * c.count)
    {
        int i     = k % c.count;
        bool wall = false;
        for (int d = 0; d < 3; ++d)
        {
            int q = coord(i, d, c.width);
            wall  = wall || q == 0 || q == c.width - 1;
        }
        if (wall)
        {
            out[k] = 0.;
            continue;
        }
        double r = b[k];
        if (x)
            for (int j = 0; j < 27; ++j)
            {
                int t = k + (j / 9 - 1) * c.width * c.width + (j / 3 % 3 - 1) * c.width + j % 3 - 1;
                r -= A[27 * i + j] * x[t];
            }
        out[k] = (x ? x[k] : 0.) + .65 * r / A[27 * i + 13];
    }
}
MARS_Q21_KERNEL void inject_grid(Mesh m, CoarseMap c, const double* x, const double* scale, double* z)
{
    MARS_Q21_LOOP(k, 3 * m.n)
    {
        int i = k % m.n;
        if (m.wall[i] || !scale[i])
        {
            z[k] = 0.;
            continue;
        }
        int offset, cell = c.locate(i, offset);
        double value = 0.;
        for (int a = 0; a < 8; ++a)
            value += c.table[offset + a] * x[(k / m.n) * c.count + c.node(cell, a)];
        z[k] = value;
    }
}
inline void grid_ready()
{
#ifdef __CUDACC__
    check(cudaStreamSynchronize(0));
#endif
}
MARS_Q21_KERNEL void mark_support(Mesh m, CoarseMap c, double* marks)
{
    MARS_Q21_LOOP(i, m.n)
    {
        if (m.wall[i]) continue;
        int offset, cell = c.locate(i, offset);
        for (int a = 0; a < 8; ++a)
            if (c.table[offset + a]) add(marks + c.node(cell, a), 1.);
    }
}
MARS_Q21_KERNEL void mask_support(CoarseMap c, int rank, double* marks)
{
    MARS_Q21_LOOP(i, c.count)
    {
        bool active = marks[i] > 0.;
        for (int d = 0; d < 3; ++d)
        {
            int t  = coord(i, d, c.width);
            active = active && t > 0 && t < c.width - 1;
        }
        marks[i] = active ? (1 << rank) : 0.;
    }
}
MARS_Q21_KERNEL void expand_support(CoarseMap c, const double* marks, int* need)
{
    MARS_Q21_LOOP(i, c.count)
    {
        int bits = 0;
        if (marks[i])
            for (int j = 0; j < 27; ++j)
                bits |= int(marks[i + (j / 9 - 1) * c.width * c.width + (j / 3 % 3 - 1) * c.width + j % 3 - 1]);
        need[i] = bits;
    }
}
MARS_Q21_KERNEL void
ring_slots(int n, int cap, int rank, const double* marks, const int* need, bool send, direct::Slot* slots)
{
    MARS_Q21_LOOP(k, cap)
    {
        const int i = k % n, peer = k / n;
        const int from = send ? rank : peer, to = send ? peer : rank;
        bool active = peer != rank && (int(marks[i]) & (1 << from)) && (need[i] & (1 << to));
        slots[k]    = direct::Slot{active ? peer : INT_MAX, 0, i, i};
    }
}
MARS_Q21_KERNEL void rank_ranges(int cap, const direct::Slot* slots, int* counts, int* ids, direct::Term* terms)
{
    MARS_Q21_LOOP(i, cap)
    {
        auto s = slots[i];
        if (s.peer == INT_MAX) continue;
        if (!i || slots[i - 1].peer != s.peer)
        {
            int j = i + 1;
            while (j < cap && slots[j].peer == s.peer)
                ++j;
            counts[s.peer] = j - i;
        }
        if (ids) ids[i] = s.local;
        if (terms) terms[i] = direct::Term{s.local, s.peer, i};
    }
}
MARS_Q21_KERNEL void
ring_probe(int n, int rank, const double* marks, const int* need, double* x, int* errors, bool verify)
{
    MARS_Q21_LOOP(k, 3 * n)
    {
        const int i = k % n, bits = int(marks[i]);
        const double factor = 1. + k;
        if (!verify)
            x[k] = factor * (bits & (1 << rank));
        else if ((need[i] & (1 << rank)) && x[k] != factor * bits)
        {
#ifdef __CUDACC__
            atomicAdd(errors, 1);
#else
            ++*errors;
#endif
        }
    }
}
struct Ring
{
    std::unique_ptr<direct::Messages> messages;
    std::unique_ptr<Buffer<int>> ids;
    std::unique_ptr<Buffer<direct::Term>> terms;
    std::unique_ptr<Buffer<>> src, dst;
    int sent = 0, received = 0;
    void setup(Mesh m, CoarseMap c, int rank, int ranks, double* marks, double* scratch)
    {
        require(ranks > 1 && ranks <= 8, "ring probe rank bound");
        int n = c.count, cap = direct::room(1LL * n * ranks);
        zero(marks, n);
        MARS_Q21_RUN(mark_support, m.n, m, c, marks);
        MARS_Q21_RUN(mask_support, n, c, rank, marks);
        direct::sum_grid(rank, ranks, marks, scratch, n);
        Buffer<int> need(n), counts(ranks);
        MARS_Q21_RUN(expand_support, n, c, marks, need.p);
        Buffer<direct::Slot> slots(cap);
        ids   = std::make_unique<Buffer<int>>(cap);
        terms = std::make_unique<Buffer<direct::Term>>(cap);
        std::vector<int> zeros(ranks, 0);
        auto build = [&](bool send)
        {
            counts.put(zeros.data());
            MARS_Q21_RUN(ring_slots, cap, n, cap, rank, marks, need.p, send, slots.p);
            direct::sort_plan(slots.p, cap);
            MARS_Q21_RUN(rank_ranges, cap, cap, slots.p, counts.p, send ? ids->p : nullptr, send ? nullptr : terms->p);
            return counts.read();
        };
        auto outgoing = build(true), incoming = build(false);
        std::vector<int> peers, so{0}, ro{0};
        for (int j = 0; j < ranks; ++j)
            if (outgoing[j] || incoming[j])
            {
                peers.push_back(j);
                so.push_back(so.back() + outgoing[j]);
                ro.push_back(ro.back() + incoming[j]);
            }
        sent     = so.back();
        received = ro.back();
        direct::sort_plan(terms->p, received);
        messages = std::make_unique<direct::Messages>(peers, so, ro);
        src      = std::make_unique<Buffer<>>(direct::room(3LL * sent));
        dst      = std::make_unique<Buffer<>>(direct::room(3LL * received));
        Buffer<int> errors(1);
        errors.put(zeros.data());
        MARS_Q21_RUN(ring_probe, 3 * n, n, rank, marks, need.p, scratch, errors.p, false);
        sum(rank, n, scratch);
        MARS_Q21_RUN(ring_probe, 3 * n, n, rank, marks, need.p, scratch, errors.p, true);
        require(!errors.read()[0], "incorrect coarse ring sum");
    }
    void sum(int rank, int n, double* x)
    {
        if (sent) { MARS_Q21_RUN(direct::pack_fields, sent, sent, ids->p, n, 3, x, src->p); }
        messages->post(src->p, dst->p, 3, 20216);
        messages->wait();
        if (received) { MARS_Q21_RUN(direct::ordered_sum, received, received, terms->p, rank, n, 3, dst->p, x); }
    }
};
MARS_Q21_KERNEL void map_patch(Mesh m, CoarseMap c, int* slots, int* status)
{
    MARS_Q21_LOOP(i, m.n)
    {
        if (m.wall[i]) continue;
        int offset, cell = c.locate(i, offset);
        int* entry = slots + 512 * cell + offset / 8;
#ifdef __CUDACC__
        if (atomicAdd(entry, i + 1)) atomicAdd(status + 1, 1);
#else
        if (*entry) ++status[1];
        *entry = i + 1;
#endif
    }
}
MARS_Q21_KERNEL void list_patches(int n, const int* slots, int* active, int* status)
{
    MARS_Q21_LOOP(i, n)
    {
        for (int j = 0; j < 512; ++j)
            if (slots[512 * i + j])
            {
#ifdef __CUDACC__
                int k = atomicAdd(status, 1);
#else
                int k = status[0]++;
#endif
                active[k] = i;
                break;
            }
    }
}
MARS_Q21_DEV void fold_line(const double* v, int stride, double& lo, double& hi)
{
    lo = v[0];
    hi = 0.;
    for (int t = 1; t < 8; ++t)
    {
        double a = v[stride * t];
        lo += (1. - .125 * t) * a;
        hi += .125 * t * a;
    }
}
MARS_Q21_DEV void fold_x(int yz,
                         int n,
                         int component,
                         const int* ids,
                         const double* mass,
                         const double* scale,
                         const double* r,
                         double* first)
{
    double v[8];
    for (int x = 0; x < 8; ++x)
    {
        int i = ids[64 * x + yz] - 1;
        v[x]  = i < 0 ? 0. : scale[i] * mass[i] * r[component * n + i];
    }
    fold_line(v, 1, first[yz], first[64 + yz]);
}
MARS_Q21_DEV void fold_y(int xz, const double* first, double* second)
{
    int x = xz / 8, z = xz % 8;
    fold_line(first + 64 * x + z, 8, second[16 * x + z], second[16 * x + 8 + z]);
}
MARS_Q21_DEV void fold_z(int xy, const double* second, CoarseMap c, int cell, double* out)
{
    double left, right;
    fold_line(second + 8 * xy, 1, left, right);
    add(out + c.node(cell, 2 * xy), left);
    add(out + c.node(cell, 2 * xy + 1), right);
}
MARS_Q21_KERNEL void patch_rhs(int count,
                               const int* active,
                               const int* slots,
                               Mesh m,
                               CoarseMap c,
                               const double* scale,
                               const double* r,
                               double* b)
{
#ifdef __CUDACC__
    __shared__ double first[128], second[32];
    int k = blockIdx.x;
#else
    double first[128], second[32];
    for (int k = 0; k < 3 * count; ++k)
#endif
    {
        const int cell = active[k / 3], component = k % 3;
        const int* ids = slots + 512 * cell;
        double* out    = b + component * c.count;
#ifdef __CUDACC__
        int lane = threadIdx.x;
        fold_x(lane, m.n, component, ids, m.mass, scale, r, first);
        __syncthreads();
        if (lane < 16) fold_y(lane, first, second);
        __syncthreads();
        if (lane < 4) fold_z(lane, second, c, cell, out);
#else
        for (int i = 0; i < 64; i++)
            fold_x(i, m.n, component, ids, m.mass, scale, r, first);
        for (int i = 0; i < 16; i++)
            fold_y(i, first, second);
        for (int i = 0; i < 4; i++)
            fold_z(i, second, c, cell, out);
#endif
    }
}
MARS_Q21_KERNEL void probe_rhs(int n, double* r) { MARS_Q21_LOOP(i, n) r[i] = 1. + (i % 31) / 32.; }
MARS_Q21_KERNEL void verify_patch(int n, const double* ref, const double* actual, int* error)
{
    MARS_Q21_LOOP(i, n)
    {
        if (!(fabs(actual[i] - ref[i]) <= 2.e-12 * fabs(ref[i])))
        {
#ifdef __CUDACC__
            atomicAdd(error, 1);
#else
            ++*error;
#endif
        }
    }
}
struct Patches
{
    Buffer<int> slots, active;
    int count = 0;
    explicit Patches(int n)
        : slots(512 * n)
        , active(n)
    {
    }
    void setup(Mesh m, CoarseMap c)
    {
        require(c.stride == 8 && active.n == c.count, "wrong tensor stride");
        Buffer<int> status(2);
        int zeroes[2] = {};
        status.put(zeroes);
#ifdef __CUDACC__
        check(cudaMemset(slots.p, 0, sizeof(int) * slots.n));
#else
        std::fill(slots.p, slots.p + slots.n, 0);
#endif
        MARS_Q21_RUN(map_patch, m.n, m, c, slots.p, status.p);
        MARS_Q21_RUN(list_patches, c.count, c.count, slots.p, active.p, status.p);
        auto h = status.read();
        require(!h[1] && h[0] <= c.count, "duplicate fine slot");
        count = h[0];
    }
    void apply(Mesh m, CoarseMap c, const double* scale, const double* r, double* b)
    {
        if (!count) return;
#ifdef __CUDACC__
        patch_rhs<<<3 * count, 64>>>(count, active.p, slots.p, m, c, scale, r, b);
        check(cudaGetLastError());
#else
        patch_rhs(count, active.p, slots.p, m, c, scale, r, b);
#endif
    }
    void probe(Mesh m, CoarseMap c, double* ref, double* actual)
    {
        Buffer<> r(3 * m.n);
        const double* scale = r.p;
        Buffer<int> error(1);
        int clear = 0;
        error.put(&clear);
        MARS_Q21_RUN(probe_rhs, r.n, r.n, r.p);
        zero(ref, 3 * c.count);
        zero(actual, 3 * c.count);
        MARS_Q21_RUN(restrict_rhs, r.n, m, c, scale, r.p, ref);
        apply(m, c, scale, r.p, actual);
        MARS_Q21_RUN(verify_patch, 3 * c.count, 3 * c.count, ref, actual, error.p);
        require(!error.read()[0], "tensor restriction disagreement");
    }
};
struct RootGrid
{
    std::unique_ptr<Patches> patches;
    Ring ring;
    bool tensor = false, measure = false;
    double phase[5]{};
    double stamp = 0.;
    void tick(int i)
    {
        if (!measure) return;
        grid_ready();
        double now = MPI_Wtime();
        if (i >= 0) phase[i] += 1000. * (now - stamp);
        stamp = now;
    }
    Buffer<> table;
    CoarseMap c;
    int rank, ranks;
    Buffer<> A, b, x, y, partial;
    RootGrid(MomentumPC& pc, int N, const int* gid, int stride)
        : table(8 * stride * stride * stride)
        , c{2 * N / stride + 1, stride, (2 * N / stride + 1) * (2 * N / stride + 1) * (2 * N / stride + 1), gid,
            table.p}
        , rank(pc.exchange.owned.rank)
        , A(27 * c.count)
        , b(3 * c.count)
        , x(3 * c.count)
        , y(3 * c.count)
        , partial(x.n)
    {
        require(N % (stride / 2) == 0 && (stride == 4 || stride == 8), "unsupported h grid");
        Buffer<> local(27 * c.count);
        require(MPI_Comm_size(MPI_COMM_WORLD, &ranks) == MPI_SUCCESS, "coarse communicator");
        zero(A.p, A.n);
        MARS_Q21_RUN(composite_basis, table.n / 8, c);
        MARS_Q21_RUN(coarse_matrix, 54 * pc.m.ne + pc.m.n, pc.m, c, pc.local_mass.p, pc.conductance.p, A.p);
        direct::sum_grid(rank, ranks, A.p, local.p, A.n);
        ring.setup(pc.m, c, rank, ranks, partial.p, b.p);
        patches = std::make_unique<Patches>(c.count);
        patches->setup(pc.m, c);
        patches->probe(pc.m, c, partial.p, b.p);
        grid_ready();
    }
    void correct(MomentumPC& pc, const double* scale, const double* r, double* z, int sweeps)
    {
        require(sweeps == 2, "one ring needs two Jacobi sweeps");
        tick(-1);
        zero(partial.p, partial.n);
        if (tensor)
            patches->apply(pc.m, c, scale, r, partial.p);
        else
            MARS_Q21_RUN(restrict_rhs, 3 * pc.m.n, pc.m, c, scale, r, partial.p);
        tick(0);
        ring.sum(rank, c.count, partial.p);
        tick(1);
        MARS_Q21_RUN(coarse_relax, x.n, c, A.p, partial.p, nullptr, y.p);
        MARS_Q21_RUN(coarse_relax, x.n, c, A.p, partial.p, y.p, x.p);
        tick(2);
        MARS_Q21_RUN(inject_grid, 3 * pc.m.n, pc.m, c, x.p, scale, z);
        tick(3);
        if (measure) ++phase[4];
    }
};
MARS_Q21_KERNEL void
subtract_grid(Mesh m, VelocityRows rows, const double* local_mass, const double* scale, const double* u, double* rhs)
{
    MARS_Q21_LOOP(k, 3 * m.n)
    {
        int i = k % m.n;
        if (!m.wall[i] && scale[i] > 0.)
            rhs[k] -=
                (local_mass[i] * u[k] + velocity_flux(m, rows, i, u + (k - i))) / (m.mass[i] * scale[i] * scale[i]);
    }
}
MARS_Q21_KERNEL void restore_grid(Mesh m, const double* scale, const double* u, double* z, double* saved)
{
    MARS_Q21_LOOP(k, 3 * m.n)
    {
        double f = scale[k % m.n];
        z[k] += f * f * u[k];
        saved[k] = z[k];
    }
}

} // namespace mars::fem::q21
