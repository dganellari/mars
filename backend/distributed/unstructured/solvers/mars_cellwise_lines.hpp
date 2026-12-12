#pragma once
// Node-line Jacobi: the p-multigrid smoother of the cell-wise solvers on stretched elements, in
// place of point Jacobi. Elements are chained into lines along their thin axis (the reference
// axis with the shortest mean edge; two elements chain through a face that lies across the thin
// axis of both). Every free node belongs to exactly one block, a run of nodes along the thin axis
// of its element line, on the rank that counts the node. A block's matrix is the assembled
// operator restricted to it: the assembled diagonal, and off the diagonal the sum over the
// elements that hold both nodes, the line's own element and the lateral neighbours of a node
// line on a face or an edge of it (their line matrices from their stored geometry). Neighbours
// on other ranks have no geometry here and give the diagonal only, which keeps the block
// positive definite. It is banded (bandwidth P), factored once by banded Cholesky and solved by
// one thread, so the longest block sets the solve time on a rank once its GPU is not full;
// max_block > 0 cuts runs into blocks of at most that many rows (a weaker smoother, opt-in);
// ahead > 0 loads each row's values that many rows early (solve_ahead_kernel, same bits, opt-in).
// A scaled own-line form without the neighbours was tried and fails where lines are
// cut: rows scaled by different factors lose the near-zero row sums along a strongly coupled
// line (docs/design/cellwise_bp_fcg.md, "Node-line smoother on the GPU").
// Evidence: docs/design/cellwise_bp_fcg.md ("Smoothers for stretched elements", "Real wing
// elements and graded boxes"). Reference: scripts/bp3_smoother_study.py (NodeLines), whose
// blocks this builds in the same order; on one rank they are the same matrices.

#include "backend/distributed/unstructured/solvers/mars_cellwise_lines_host.hpp"
#include "backend/distributed/unstructured/solvers/mars_cellwise_topology.hpp"
#include "backend/distributed/unstructured/utils/mars_gpu_thrust.hpp"
#include "backend/distributed/unstructured/utils/mars_gpu_warp.cuh"

#include <thrust/device_vector.h>
#include <thrust/fill.h>
#include <thrust/functional.h>
#include <thrust/scan.h>
#include <thrust/sequence.h>
#include <thrust/sort.h>
#include <thrust/transform.h>

#include <algorithm>
#include <array>
#include <climits>
#include <cmath>
#include <cstring>
#include <memory>
#include <vector>

namespace mars {
namespace cellwise {

// ---- node blocks (device) --------------------------------------------------------------

namespace line_detail {

struct ZeroValues {
    __device__ double operator()(long long) const { return 0.0; }
};

// flag = 1 on the counting copy of every free node, 0 elsewhere.
template <int P>
__global__ void __launch_bounds__(kThreads, kMinBlocks)
counting_flag_kernel(double* __restrict__ flag, TopologyView T, ElementList set)
{
    for_each_copy_sum<P>(T, set, ZeroValues{}, [&](long long t, double, bool dirichlet, bool counted) {
        flag[t] = counted && !dirichlet ? 1.0 : 0.0;
    });
}

// flag (i + 1) at copy i of the local copies and then the ghost copies (the ghosts' flags come
// from their ranks): exactly one copy of a free node is flagged, so the sum over its copies is
// that copy's index + 1.
struct FlaggedIndex {
    const double* flag;
    const double* ghost;
    long long local_values;
    __device__ double operator()(long long i) const
    {
        return (i < local_values ? flag[i] : ghost[i - local_values]) * (double)(i + 1);
    }
};

// src[t]: the counting copy of copy t's node, a local copy (< local copies) or a ghost copy
// (counted on another rank); -1 for Dirichlet nodes.
template <int P>
__global__ void __launch_bounds__(kThreads, kMinBlocks)
source_kernel(const double* __restrict__ flag, const double* __restrict__ ghost, int* __restrict__ src, TopologyView T,
              ElementList set)
{
    const FlaggedIndex value{flag, ghost, T.local * (P + 1) * (P + 1) * (P + 1)};
    for_each_copy_sum<P>(T, set, value, [&](long long t, double sum, bool, bool) { src[t] = (int)sum - 1; });
}

// own[t] = src[t] when that is a local copy, else -1 (the node is not this rank's).
__global__ void owner_kernel(const int* __restrict__ src, long long* __restrict__ own, long long n)
{
    const long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t < n) own[t] = src[t] >= 0 && src[t] < n ? src[t] : -1;
}

// Packed upper triangle of an n x n symmetric matrix.
MARS_CW_HD inline int packed(int n, int k, int l) { return k * n - k * (k - 1) / 2 + (l - k); }

// K[packed(k, l)]: entry (k, l) of an element's matrix on its node line along axis c at
// transverse position (i, j) (on the ascending other two axes), from the element's stored
// geometry g[s Q^3 + point] (w det J J^-1 J^-T, entries 00 01 02 11 12 22) and the GLL basis B
// and its derivative DB at the Gauss points (Q x n): with V, W the values and derivatives of the
// 1D factors, the 2D sums over the transverse Gauss points are formed once per point along the
// line, then the 1D sums. line_matrices_kernel stores it for every element along its thin axis,
// M[(e n^2 + i n + j) n(n+1)/2 + packed(k, l)].
template <int P>
__device__ inline void line_matrix(const double* __restrict__ g, int c, int i, int j, const double* __restrict__ B,
                                   const double* __restrict__ DB, double (&K)[(P + 1) * (P + 2) / 2])
{
    constexpr int n = P + 1, Q = P + 2, q3 = Q * Q * Q, NP = n * (n + 1) / 2;
    int ka, kb;
    other_axes(c, ka, kb);
    auto s = [](int r, int q) {
        const int lo = r < q ? r : q, hi = r < q ? q : r;
        return lo == 0 ? hi : (lo == 1 ? 2 + hi : 5);
    };
    const double* gaa = g + s(ka, ka) * q3;
    const double* gbb = g + s(kb, kb) * q3;
    const double* gab = g + s(ka, kb) * q3;
    const double* gcc = g + s(c, c) * q3;
    const double* gac = g + s(ka, c) * q3;
    const double* gbc = g + s(kb, c) * q3;
    int stride[3];
    stride[0] = Q * Q, stride[1] = Q, stride[2] = 1;
#pragma unroll
    for (int k = 0; k < NP; ++k) K[k] = 0.0;
    for (int qc = 0; qc < Q; ++qc) {
        double vv = 0.0, ww = 0.0, vw = 0.0;   // weights of V V', W W' and V W' + W V' along the line
        for (int qa = 0; qa < Q; ++qa) {
            const double Vi = B[qa * n + i], Wi = DB[qa * n + i];
            for (int qb = 0; qb < Q; ++qb) {
                const double Vj = B[qb * n + j], Wj = DB[qb * n + j];
                const int pt = qa * stride[ka] + qb * stride[kb] + qc * stride[c];
                vv += gaa[pt] * Wi * Wi * Vj * Vj + gbb[pt] * Vi * Vi * Wj * Wj + 2.0 * gab[pt] * Wi * Vi * Wj * Vj;
                ww += gcc[pt] * Vi * Vi * Vj * Vj;
                vw += gac[pt] * Wi * Vi * Vj * Vj + gbc[pt] * Vi * Vi * Wj * Vj;
            }
        }
#pragma unroll
        for (int k = 0; k < n; ++k)
#pragma unroll
            for (int l = k; l < n; ++l) {
                const double Vk = B[qc * n + k], Wk = DB[qc * n + k], Vl = B[qc * n + l], Wl = DB[qc * n + l];
                K[packed(n, k, l)] += vv * Vk * Vl + ww * Wk * Wl + vw * (Vk * Wl + Wk * Vl);
            }
    }
}

// Entry (a, b) of an element's matrix for any two of its nodes (coordinates a, b), from its stored
// geometry g by quadrature: the couplings a lateral element adds where a node line turns a corner
// in it (build_kernel), which are not on one of its node lines.
template <int P>
__device__ inline double element_entry(const double* __restrict__ g, const int (&a)[3], const int (&b)[3],
                                       const double* __restrict__ B, const double* __restrict__ DB)
{
    constexpr int n = P + 1, Q = P + 2, q3 = Q * Q * Q;
    double sum = 0.0;
    for (int q0 = 0; q0 < Q; ++q0)
        for (int q1 = 0; q1 < Q; ++q1)
            for (int q2 = 0; q2 < Q; ++q2) {
                const int pt = (q0 * Q + q1) * Q + q2;
                const double va0 = B[q0 * n + a[0]], va1 = B[q1 * n + a[1]], va2 = B[q2 * n + a[2]];
                const double vb0 = B[q0 * n + b[0]], vb1 = B[q1 * n + b[1]], vb2 = B[q2 * n + b[2]];
                const double ga[3] = {DB[q0 * n + a[0]] * va1 * va2, va0 * DB[q1 * n + a[1]] * va2,
                                      va0 * va1 * DB[q2 * n + a[2]]};
                const double gb[3] = {DB[q0 * n + b[0]] * vb1 * vb2, vb0 * DB[q1 * n + b[1]] * vb2,
                                      vb0 * vb1 * DB[q2 * n + b[2]]};
                sum += g[pt] * ga[0] * gb[0] + g[3 * q3 + pt] * ga[1] * gb[1] + g[5 * q3 + pt] * ga[2] * gb[2] +
                       g[q3 + pt] * (ga[0] * gb[1] + ga[1] * gb[0]) + g[2 * q3 + pt] * (ga[0] * gb[2] + ga[2] * gb[0]) +
                       g[4 * q3 + pt] * (ga[1] * gb[2] + ga[2] * gb[1]);
            }
    return sum;
}

template <int P>
__global__ void line_matrices_kernel(const double* __restrict__ G, const int* __restrict__ axis,
                                     const double* __restrict__ B, const double* __restrict__ DB, long long E,
                                     double* __restrict__ M)
{
    constexpr int n = P + 1, n2 = n * n, q3 = (P + 2) * (P + 2) * (P + 2), NP = n * (n + 1) / 2;
    const long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= E * n2) return;
    const long long e = t / n2;
    double K[NP];
    line_matrix<P>(G + e * 6 * q3, axis[e], (int)(t % n2) / n, (int)(t % n2) % n, B, DB, K);
    double* out = M + t * NP;
#pragma unroll
    for (int k = 0; k < NP; ++k) out[k] = K[k];
}

// Visits the nodes of chain `chain` (line chain / (P+1)^2, transverse position chain % (P+1)^2
// in the line's first element) in order: visit(m, s, k, i, j, copy), s the position 0 .. P in
// entry m (s = 0 is skipped after the first entry: it is the previous element's last node),
// k its coordinate along the thin axis, (i, j) the transverse position in the element's frame.
template <int P, typename Visit>
__device__ inline void walk_chain(long long chain, const int* __restrict__ start, const int* __restrict__ elem,
                                  const unsigned char* __restrict__ code, Visit&& visit)
{
    constexpr int n = P + 1, n2 = n * n, n3 = n2 * n;
    const long long l = chain / n2;
    const int i0 = (int)(chain % n2) / n, j0 = (int)(chain % n2) % n;
    for (int m = start[l]; m < start[l + 1]; ++m) {
        const int cd = code[m], a = cd & 3;
        const bool rev = (cd >> 2) & 1;
        int i = i0, j = j0, k1, k2;
        transverse(cd >> 3, P, i, j);
        other_axes(a, k1, k2);
        for (int s = m == start[l] ? 0 : 1; s <= P; ++s) {
            int x[3];
            x[a] = rev ? P - s : s;
            x[k1] = i;
            x[k2] = j;
            visit(m, s, x[a], i, j, (long long)elem[m] * n3 + (x[0] * n + x[1]) * n + x[2]);
        }
    }
}

// Every chain proposes itself for the nodes it passes; the lowest chain (longest line first,
// then transverse position) wins a node, as the reference's sequential claims.
template <int P>
__global__ void claim_kernel(const int* __restrict__ start, const int* __restrict__ elem,
                             const unsigned char* __restrict__ code, const long long* __restrict__ own,
                             unsigned long long* __restrict__ claim, long long chains)
{
    const long long chain = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (chain >= chains) return;
    walk_chain<P>(chain, start, elem, code, [&](int, int, int, int, int, long long t) {
        const long long cc = own[t];
        if (cc >= 0) atomicMin(claim + cc, (unsigned long long)chain);
    });
}

// Rows (won nodes) and blocks of every chain: runs of won nodes, cut every cap rows.
template <int P>
__global__ void count_kernel(const int* __restrict__ start, const int* __restrict__ elem,
                             const unsigned char* __restrict__ code, const long long* __restrict__ own,
                             const unsigned long long* __restrict__ claim, long long chains, int cap,
                             long long* __restrict__ rows, long long* __restrict__ runs)
{
    const long long chain = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (chain >= chains) return;
    long long r = 0, b = 0;
    int len = 0;   // rows of the current run so far
    walk_chain<P>(chain, start, elem, code, [&](int, int, int, int, int, long long t) {
        const long long cc = own[t];
        const bool won = cc >= 0 && claim[cc] == (unsigned long long)chain;
        r += won;
        len = won ? len + 1 : 0;
        b += won && (len - 1) % cap == 0;
    });
    rows[chain] = r;
    runs[chain] = b;
}

// Device views of ElementLines' neighbour tables and of the level's geometry and basis.
struct LineNeighbours {
    const int *face_elem, *edge_start, *edge_elem;
    const unsigned char *face_code, *edge_code;
    const double *G, *B, *DB;
};

// The chain's blocks: their rows (counting copies) and band matrices A[row * (P+1) + d] =
// A(row, row - d): the assembled diagonal, and off it the sums over the line's own element (M)
// and its lateral neighbours on this rank (line_matrix from their geometry), in a fixed order;
// then banded Cholesky in place (L(row, row - d)). At an edge of valence 3 one lateral element
// borders two consecutive line elements and the node line turns a corner in it: its couplings
// between the nodes before and after the joint are added too (element_entry). One thread per
// chain. bad is set when a pivot is not positive. A run longer than cap rows is cut into blocks
// of cap rows; the factorization only couples rows of one block, so couplings across a cut drop.
template <int P>
__global__ void build_kernel(const int* __restrict__ start, const int* __restrict__ elem,
                             const unsigned char* __restrict__ code, const long long* __restrict__ own,
                             const unsigned long long* __restrict__ claim, const double* __restrict__ M,
                             LineNeighbours nb, const double* __restrict__ diag, const long long* __restrict__ row_off,
                             const long long* __restrict__ run_off, long long chains, int cap,
                             long long* __restrict__ row_copy,
                             long long* __restrict__ block_row, int* __restrict__ block_len, double* __restrict__ A,
                             int* __restrict__ bad)
{
    constexpr int n = P + 1, n2 = n * n, NP = n * (n + 1) / 2, q3 = (P + 2) * (P + 2) * (P + 2);
    const long long chain = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (chain >= chains) return;
    long long row = row_off[chain], b = run_off[chain] - 1, seg[P + 1], prev_seg[P + 1];
    int kseg[P + 1], prev_kseg[P + 1];
    bool prev = false;
    int cur = -1, ci = 0, cj = 0, prev_cur = -1, prev_ci = 0, prev_cj = 0;
    double K[NP];
    // visit(element, axis, c1, c2, flip) for the lateral elements of entry m's node line at
    // transverse position (i, j): the element across the face it lies on, or the other elements
    // of its edge; the line runs along their axis at coordinates (c1, c2) on their two other
    // axes, reversed when flip.
    auto laterals = [&](int m, int i, int j, auto&& visit) {
        const bool on1 = i == 0 || i == P, on2 = j == 0 || j == P;
        if (on1 && on2) {
            const int g = (i == P) + 2 * (j == P);
            for (int q = nb.edge_start[m * 4 + g]; q < nb.edge_start[m * 4 + g + 1]; ++q) {
                const int ec = nb.edge_code[q];
                visit(nb.edge_elem[q], ec & 3, (ec >> 2 & 1) * P, (ec >> 3 & 1) * P, (ec >> 4) & 1);
            }
        } else if (on1 || on2) {
            const int f = on1 ? (i == P) : 2 + (j == P), other = nb.face_elem[m * 4 + f];
            if (other >= 0) {
                const int fc = nb.face_code[m * 4 + f], an = fc & 3, kn = (fc >> 2) & 3, t = on1 ? j : i;
                int x[3], o1, o2;
                x[kn] = (fc >> 4 & 1) * P;
                x[3 - an - kn] = (fc >> 6 & 1) ? P - t : t;
                other_axes(an, o1, o2);
                visit(other, an, x[o1], x[o2], (fc >> 5) & 1);
            }
        }
    };
    // The segment's pairs within one run, off the diagonal, from Kp in coordinates along the
    // line that run the other way when flip.
    auto add = [&](const double* Kp, bool flip) {
        for (int s1 = 0; s1 < P; ++s1) {
            if (seg[s1] < 0) continue;
            for (int s2 = s1 + 1; s2 <= P && seg[s2] >= 0; ++s2) {
                int k = flip ? P - kseg[s1] : kseg[s1], l = flip ? P - kseg[s2] : kseg[s2];
                if (k > l) {
                    const int t = k;
                    k = l;
                    l = t;
                }
                A[seg[s2] * (P + 1) + (s2 - s1)] += Kp[packed(n, k, l)];
            }
        }
    };
    // Element en, lateral to the previous segment (its line along axis ap at (w1, w2), flip fp) and
    // to this one (along an at (v1, v2), flip fl): its couplings between the previous segment's
    // nodes before the joint and this segment's after it, within one run and the band.
    auto corner = [&](int en, int ap, int w1, int w2, int fp, int an, int v1, int v2, int fl) {
        const double* g = nb.G + (long long)en * 6 * q3;
        int pa, pb, ca, cb;
        other_axes(ap, pa, pb);
        other_axes(an, ca, cb);
        for (int s1 = 0; s1 < P; ++s1) {
            bool run = true;
            for (int q = s1; q <= P; ++q) run = run && prev_seg[q] >= 0;
            if (!run) continue;
            for (int s2 = 1; s2 <= P && seg[s2] >= 0; ++s2) {
                const long long d = seg[s2] - prev_seg[s1];
                if (d > P) break;
                int x[3], y[3];
                x[ap] = fp ? P - prev_kseg[s1] : prev_kseg[s1];
                x[pa] = w1;
                x[pb] = w2;
                y[an] = fl ? P - kseg[s2] : kseg[s2];
                y[ca] = v1;
                y[cb] = v2;
                A[seg[s2] * (P + 1) + d] += element_entry<P>(g, x, y, nb.B, nb.DB);
            }
        }
    };
    // Entry cur at transverse position (ci, cj): the corner couplings with the previous entry,
    // its own matrix, then its lateral elements' line matrices.
    auto flush = [&]() {
        if (prev_cur >= 0)
            laterals(cur, ci, cj, [&](int en, int an, int v1, int v2, int fl) {
                laterals(prev_cur, prev_ci, prev_cj, [&](int ep, int ap, int w1, int w2, int fp) {
                    if (ep == en) corner(en, ap, w1, w2, fp, an, v1, v2, fl);
                });
            });
        add(M + ((long long)elem[cur] * n2 + ci * n + cj) * NP, false);
        laterals(cur, ci, cj, [&](int en, int an, int v1, int v2, int fl) {
            line_matrix<P>(nb.G + (long long)en * 6 * q3, an, v1, v2, nb.B, nb.DB, K);
            add(K, fl);
        });
    };
    walk_chain<P>(chain, start, elem, code, [&](int m, int s, int k, int i, int j, long long t) {
        if (m != cur) {
            if (cur >= 0) {
                flush();
                for (int q = 0; q <= P; ++q) prev_seg[q] = seg[q], prev_kseg[q] = kseg[q];
                prev_cur = cur, prev_ci = ci, prev_cj = cj;
            }
            for (int q = 0; q <= P; ++q) seg[q] = -1;
            if (cur >= 0) {   // position 0: the previous element's last node
                seg[0] = prev ? row - 1 : -1;
                kseg[0] = (code[m] >> 2) & 1 ? P : 0;
            }
            cur = m, ci = i, cj = j;
        }
        const long long cc = own[t];
        const bool won = cc >= 0 && claim[cc] == (unsigned long long)chain;
        kseg[s] = k;
        if (won) {
            if (!prev || row - block_row[b] == cap) {
                ++b;
                block_row[b] = row;
            }
            row_copy[row] = cc;
            seg[s] = row++;
            block_len[b] = (int)(row - block_row[b]);
        }
        prev = won;
    });
    if (cur >= 0) flush();
    for (long long q = run_off[chain]; q <= b; ++q) {
        const long long r0 = block_row[q];
        const int len = block_len[q];
        for (int r = 0; r < len; ++r) {
            double* Lr = A + (r0 + r) * (P + 1);
            Lr[0] = diag[row_copy[r0 + r]];
            const int w = r < P ? r : P;
            for (int d = w; d >= 1; --d) {
                const double* Lj = A + (r0 + r - d) * (P + 1);
                double sum = Lr[d];
                for (int u = d + 1; u <= w; ++u) sum -= Lr[u] * Lj[u - d];
                Lr[d] = sum / Lj[0];
            }
            double sum = Lr[0];
            for (int d = 1; d <= w; ++d) sum -= Lr[d] * Lr[d];
            if (!(sum > 0.0)) atomicExch(bad, 1);
            Lr[0] = sqrt(sum > 0.0 ? sum : 1.0);
        }
    }
}

// Blocks in order of decreasing length, 32 to a warp: lane q % 32 of warp q / 32 holds sorted
// block q; row r of a warp's blocks is stored lane-interleaved at row slot warp_off[w] + r.
// Blocks from q0 on (the ones before are solved by warps).
template <int P>
__global__ void interleave_kernel(const int* __restrict__ order, const long long* __restrict__ block_row,
                                  const int* __restrict__ block_len, const long long* __restrict__ warp_off,
                                  const double* __restrict__ A, const long long* __restrict__ row_copy, long long q0,
                                  long long blocks, double* __restrict__ L, long long* __restrict__ copy,
                                  int* __restrict__ len)
{
    const long long q = q0 + (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (q >= blocks) return;
    const int b = order[q], lane = (int)(q & 31), m = block_len[b];
    const long long base = warp_off[q >> 5], r0 = block_row[b];
    len[q] = m;
    for (int r = 0; r < m; ++r) {
        for (int d = 0; d <= P; ++d) L[((base + r) * (P + 1) + d) * 32 + lane] = A[(r0 + r) * (P + 1) + d];
        copy[(base + r) * 32 + lane] = row_copy[r0 + r];
    }
}

// s = DSS(b - y) on the counting copies of free nodes (the only copies the blocks read).
template <int P>
__global__ void __launch_bounds__(kThreads, kMinBlocks)
residual_kernel(const double* __restrict__ b, const double* __restrict__ y, const double* __restrict__ ghost,
                double* __restrict__ s, TopologyView T, ElementList set)
{
    const ResidualValues value{b, y, ghost, T.local * (P + 1) * (P + 1) * (P + 1)};
    for_each_copy_sum<P>(T, set, value, [&](long long t, double sum, bool dirichlet, bool counted) {
        if (counted && !dirichlet) s[t] = sum;
    });
}

// z = L^-T L^-1 s per block, written to the blocks' counting copies (one thread per block).
// Forward: y_r = (s_r - sum_d L(r, r-d) y_(r-d)) / L(r, r); backward from the last row, each
// solved z_r pushes L(r, r-d) z_r to the next P rows' sums. Both keep P values in registers.
template <int P>
__global__ void __launch_bounds__(kThreads)
solve_kernel(const double* __restrict__ L, const long long* __restrict__ copy, const int* __restrict__ len,
             const long long* __restrict__ warp_off, const double* __restrict__ s, double* __restrict__ z,
             long long blocks)
{
    const long long q = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (q >= blocks) return;
    const int lane = (int)(q & 31), m = len[q];
    const long long base = warp_off[q >> 5];
    double ring[P];
#pragma unroll
    for (int d = 0; d < P; ++d) ring[d] = 0.0;
    for (int r = 0; r < m; ++r) {
        const double* Lr = L + (base + r) * (P + 1) * 32 + lane;
        const long long t = copy[(base + r) * 32 + lane];
        double acc = s[t];
#pragma unroll
        for (int d = 1; d <= P; ++d) acc -= Lr[d * 32] * ring[d - 1];
        const double v = acc / Lr[0];
        z[t] = v;
#pragma unroll
        for (int d = P - 1; d > 0; --d) ring[d] = ring[d - 1];
        ring[0] = v;
    }
#pragma unroll
    for (int d = 0; d < P; ++d) ring[d] = 0.0;
    for (int r = m - 1; r >= 0; --r) {
        const double* Lr = L + (base + r) * (P + 1) * 32 + lane;
        const long long t = copy[(base + r) * 32 + lane];
        const double v = (z[t] - ring[0]) / Lr[0];
        z[t] = v;
#pragma unroll
        for (int d = 1; d <= P; ++d) ring[d - 1] = (d < P ? ring[d] : 0.0) + Lr[d * 32] * v;
    }
}

// solve_kernel with each row's loads issued D rows early. There, a row waits on its copy index,
// then on s (forward) or z (backward), then on the row before it: two memory round trips a row,
// about 1.7 us on the wing at 128 GPUs, so a rank's longest block (1,231 rows at p = 7) set its
// solve time. Here row r is solved from registers while L and s (or z) of row r + D (r - D going
// back) are on their way, and the copy index of row r + 2D, since s and z are read at it. The
// backward reads z of rows it has not written yet, so loading them early is safe. The early loads
// are not guarded but clamped to the block's last (first) row, whose extra values go unused: with
// a guard the compiler loaded into a scratch register and copied it into the slot right away,
// which waited for the load (ncu, job 5618076). Same operations in the same order as solve_kernel
// and the generated solve: the same bits.
template <int P, int D>
__global__ void __launch_bounds__(kThreads)
solve_ahead_kernel(const double* __restrict__ L, const long long* __restrict__ copy, const int* __restrict__ len,
                   const long long* __restrict__ warp_off, const double* __restrict__ s, double* __restrict__ z,
                   long long blocks)
{
    const long long q = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (q >= blocks) return;
    const int m = len[q];
    if (m == 0) return;
    const int last = m - 1;
    const long long base = warp_off[q >> 5], lane = q & 31;
    const double* Lb = L + base * (P + 1) * 32 + lane;   // row r, entry d at Lb[(r (P + 1) + d) 32]
    const long long* cb = copy + base * 32 + lane;        // row r at cb[r 32]
    auto load_row = [&](int r, double(&l)[P + 1]) {
#pragma unroll
        for (int d = 0; d <= P; ++d) l[d] = Lb[((long long)r * (P + 1) + d) * 32];
    };
    auto up = [&](int r) { return r < last ? r : last; };   // forward rows, clamped
    auto down = [&](int k) { return k < last ? last - k : 0; };   // row of backward step k, clamped
    auto forward = [&](double(&ring)[P], double x, const double(&l)[P + 1], int t) {
        double acc = x;
#pragma unroll
        for (int d = 1; d <= P; ++d) acc = fma(-l[d], ring[d - 1], acc);
        const double v = acc / l[0];
        z[t] = v;
#pragma unroll
        for (int d = P - 1; d > 0; --d) ring[d] = ring[d - 1];
        ring[0] = v;
    };
    auto backward = [&](double(&ring)[P], double x, const double(&l)[P + 1], int t) {
        const double v = (x - ring[0]) / l[0];
        z[t] = v;
#pragma unroll
        for (int d = 1; d <= P; ++d) ring[d - 1] = fma(l[d], v, d < P ? ring[d] : 0.0);
    };
    // Slot j holds a row's copy index t, its s or z value x and its L; tn: the copy index D rows on.
    // Copy indices fit an int (NodeLines checks the copy count).
    int t[D], tn[D];
    double x[D], l[D][P + 1], ring[P];

#pragma unroll
    for (int j = 0; j < D; ++j) {
        t[j] = (int)cb[(long long)up(j) * 32];
        tn[j] = (int)cb[(long long)up(D + j) * 32];
    }
#pragma unroll
    for (int j = 0; j < D; ++j) {
        x[j] = s[t[j]];
        load_row(up(j), l[j]);
    }
#pragma unroll
    for (int d = 0; d < P; ++d) ring[d] = 0.0;
    int r0 = 0;
    for (; r0 + D <= m; r0 += D) {
#pragma unroll
        for (int j = 0; j < D; ++j) {
            const int r = r0 + j;
            forward(ring, x[j], l[j], t[j]);
            t[j] = tn[j];
            x[j] = s[t[j]];
            load_row(up(r + D), l[j]);
            tn[j] = (int)cb[(long long)up(r + 2 * D) * 32];
        }
    }
#pragma unroll
    for (int j = 0; j < D; ++j)
        if (r0 + j < m) forward(ring, x[j], l[j], t[j]);

    // Backward: slot j holds row last - k for step k = k0 + j.
#pragma unroll
    for (int j = 0; j < D; ++j) {
        t[j] = (int)cb[(long long)down(j) * 32];
        tn[j] = (int)cb[(long long)down(D + j) * 32];
    }
#pragma unroll
    for (int j = 0; j < D; ++j) {
        x[j] = z[t[j]];
        load_row(down(j), l[j]);
    }
#pragma unroll
    for (int d = 0; d < P; ++d) ring[d] = 0.0;
    int k0 = 0;
    for (; k0 + D <= m; k0 += D) {
#pragma unroll
        for (int j = 0; j < D; ++j) {
            const int k = k0 + j;
            backward(ring, x[j], l[j], t[j]);
            t[j] = tn[j];
            x[j] = z[t[j]];
            load_row(down(k + D), l[j]);
            tn[j] = (int)cb[(long long)down(k + 2 * D) * 32];
        }
    }
#pragma unroll
    for (int j = 0; j < D; ++j)
        if (k0 + j < m) backward(ring, x[j], l[j], t[j]);
}

// Long blocks, one warp each. One thread walks a block row by row and every row waits on two
// dependent loads (copy index, then s), so a rank's solve time follows its longest block once
// the GPU is not full (wing, 128 GPUs). Here the block is cut into 32 segments of m =
// ceil(rows / 32) rows, one per lane: row r is in lane r / m, stored at group g0 + r % m, so a
// warp's 32 rows of one step are contiguous. Each lane solves its segment twice: first from a
// zero incoming state, together with the response to each of the P incoming values (the P x P
// transfer matrix); then the lanes pass the true incoming state along the warp (P values, 32
// steps); then each lane solves its segment again from it. Same matrices as the one-thread
// solve; the rounding differs.
template <int P>
struct WarpBlock {
    const double* L;
    const long long* copy;
    long long g0;   // first group of the block
    int rows, m, k, mk;   // block rows, rows per segment, this lane, its rows

    __host__ __device__ WarpBlock(const double* L_, const long long* copy_, long long g0_, int rows_, int k_)
        : L(L_), copy(copy_), g0(g0_), rows(rows_), m((rows_ + 31) / 32), k(k_)
    {
        const int left = rows - k * m;
        mk = left < 0 ? 0 : (left < m ? left : m);
    }
    __host__ __device__ long long slot(int r) const { return (g0 + r % m) * 32 + r / m; }
    // L(r, r - d) for d = 0..P, stored with row r.
    __host__ __device__ double lower(int r, int d) const
    {
        const long long q = slot(r);
        return L[((q >> 5) * (P + 1) + d) * 32 + (q & 31)];
    }
    // L(r + d, r), zero past the block's end.
    __host__ __device__ double upper(int r, int d) const { return r + d < rows ? lower(r + d, d) : 0.0; }
};

// The lane's segment forward from state w (w[d] = y at row start - 1 - d), leaving the last P
// values in w. RESPONSE: also carry H[j] (the state from unit incoming value j) and write
// nothing; otherwise write y to z.
template <int P, bool RESPONSE>
__host__ __device__ void warp_forward(const WarpBlock<P>& B, const double* __restrict__ s, double* __restrict__ z,
                                      double (&w)[P], double (&H)[P][P])
{
    for (int t = 0; t < B.mk; ++t) {
        const int r = B.k * B.m + t;
        const long long c = B.copy[B.slot(r)];
        double l[P];
#pragma unroll
        for (int d = 0; d < P; ++d) l[d] = B.lower(r, d + 1);
        const double inv = 1.0 / B.lower(r, 0);
        double acc = s[c];
#pragma unroll
        for (int d = 0; d < P; ++d) acc -= l[d] * w[d];
        const double v = acc * inv;
        if (!RESPONSE) z[c] = v;
#pragma unroll
        for (int d = P - 1; d > 0; --d) w[d] = w[d - 1];
        w[0] = v;
        if (RESPONSE) {
#pragma unroll
            for (int j = 0; j < P; ++j) {
                double h = 0.0;
#pragma unroll
                for (int d = 0; d < P; ++d) h -= l[d] * H[j][d];
#pragma unroll
                for (int d = P - 1; d > 0; --d) H[j][d] = H[j][d - 1];
                H[j][0] = h * inv;
            }
        }
    }
}

// The lane's segment backward from state v (v[d] = x at row end + d), reading y from z: x_r =
// (y_r - sum_d L(r + 1 + d, r) v[d]) / L(r, r). RESPONSE as in warp_forward; otherwise write x.
template <int P, bool RESPONSE>
__host__ __device__ void warp_backward(const WarpBlock<P>& B, double* __restrict__ z, double (&v)[P],
                                       double (&H)[P][P])
{
    for (int t = B.mk - 1; t >= 0; --t) {
        const int r = B.k * B.m + t;
        const long long c = B.copy[B.slot(r)];
        double u[P];
#pragma unroll
        for (int d = 0; d < P; ++d) u[d] = B.upper(r, d + 1);
        const double inv = 1.0 / B.lower(r, 0);
        double acc = z[c];
#pragma unroll
        for (int d = 0; d < P; ++d) acc -= u[d] * v[d];
        const double x = acc * inv;
        if (!RESPONSE) z[c] = x;
#pragma unroll
        for (int d = P - 1; d > 0; --d) v[d] = v[d - 1];
        v[0] = x;
        if (RESPONSE) {
#pragma unroll
            for (int j = 0; j < P; ++j) {
                double h = 0.0;
#pragma unroll
                for (int d = 0; d < P; ++d) h -= u[d] * H[j][d];
#pragma unroll
                for (int d = P - 1; d > 0; --d) H[j][d] = H[j][d - 1];
                H[j][0] = h * inv;
            }
        }
    }
}

// The lane's outgoing state from incoming state in: a + T in, T's column j = H[j].
template <int P>
__host__ __device__ void warp_transfer(const double (&a)[P], const double (&H)[P][P], const double (&in)[P],
                                       double (&out)[P])
{
#pragma unroll
    for (int i = 0; i < P; ++i) {
        double o = a[i];
#pragma unroll
        for (int j = 0; j < P; ++j) o += H[j][i] * in[j];
        out[i] = o;
    }
}

template <int P>
__host__ __device__ void warp_unit(double (&w)[P], double (&H)[P][P])
{
#pragma unroll
    for (int i = 0; i < P; ++i) {
        w[i] = 0.0;
#pragma unroll
        for (int j = 0; j < P; ++j) H[i][j] = i == j ? 1.0 : 0.0;
    }
}

#if defined(__CUDACC__) || defined(__HIPCC__)
// Every lane's incoming state, passed along the warp: lane 0 (FORWARD) or 31 starts from zero.
template <int P, bool FORWARD>
__device__ void warp_states(int k, const double (&a)[P], const double (&H)[P][P], double (&in)[P])
{
    double st[P];
#pragma unroll
    for (int i = 0; i < P; ++i) st[i] = 0.0, in[i] = 0.0;
    for (int step = 0; step < 32; ++step) {
        const int from = FORWARD ? step : 31 - step;
#pragma unroll
        for (int i = 0; i < P; ++i) in[i] = k == from ? st[i] : in[i];
        double out[P];
        warp_transfer<P>(a, H, st, out);
#pragma unroll
        for (int i = 0; i < P; ++i) st[i] = mars::shflGroup(out[i], from, 32);
    }
}

// z = L^-T L^-1 s for the long blocks, one warp per block (WarpBlock layout).
template <int P>
__global__ void __launch_bounds__(kThreads)
warp_solve_kernel(const double* __restrict__ L, const long long* __restrict__ copy, const int* __restrict__ len,
                  const long long* __restrict__ group, const double* __restrict__ s, double* __restrict__ z,
                  long long blocks)
{
    const long long q = ((long long)blockIdx.x * blockDim.x + threadIdx.x) >> 5;
    if (q >= blocks || len[q] == 0) return;   // the same for the whole warp
    const WarpBlock<P> B(L, copy, group[q], len[q], (int)(threadIdx.x & 31));
    double a[P], H[P][P], in[P];
    warp_unit<P>(a, H);
    warp_forward<P, true>(B, s, z, a, H);
    warp_states<P, true>(B.k, a, H, in);
    warp_forward<P, false>(B, s, z, in, H);
    warp_unit<P>(a, H);
    warp_backward<P, true>(B, z, a, H);
    warp_states<P, false>(B.k, a, H, in);
    warp_backward<P, false>(B, z, in, H);
}
#endif

// The long blocks' rows into the WarpBlock layout (one thread per block).
template <int P>
__global__ void interleave_warp_kernel(const int* __restrict__ order, const long long* __restrict__ block_row,
                                       const int* __restrict__ block_len, const long long* __restrict__ group,
                                       const double* __restrict__ A, const long long* __restrict__ row_copy,
                                       long long blocks, double* __restrict__ L, long long* __restrict__ copy,
                                       int* __restrict__ len)
{
    const long long q = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (q >= blocks) return;
    const int b = order[q], rows = block_len[b];
    const long long r0 = block_row[b];
    len[q] = rows;
    const WarpBlock<P> B(L, copy, group[q], rows, 0);
    for (int r = 0; r < rows; ++r) {
        const long long t = B.slot(r);
        for (int d = 0; d <= P; ++d) L[((t >> 5) * (P + 1) + d) * 32 + (t & 31)] = A[(r0 + r) * (P + 1) + d];
        copy[t] = row_copy[r0 + r];
    }
}

// The Chebyshev step from the block solution, which holds each node's value on its counting
// copy only: every copy reads it there (src; a ghost copy for a node counted on another rank,
// zero for a Dirichlet node), d = c1 d + c2 z (FIRST: c2 z), x = d when assign, else x += d. A
// DSS would give the same bits (one value and zeros), with more traffic.
template <bool FIRST, int N3>
__global__ void __launch_bounds__(kThreads)
update_kernel(const double* __restrict__ zc, const double* __restrict__ ghost, const int* __restrict__ src,
              double* __restrict__ d, double* __restrict__ x, double c1, double c2, bool assign, long long local_values,
              ElementList set)
{
    for (long long i = (long long)blockIdx.x * blockDim.x + threadIdx.x; i < set.count * N3;
         i += (long long)gridDim.x * blockDim.x) {
        const long long t = (set.ids ? (long long)set.ids[i / N3] : i / N3) * N3 + i % N3;
        const int j = src[t];
        const double zt = j < 0 ? 0.0 : (j < local_values ? zc[j] : ghost[j - local_values]);
        const double dn = FIRST ? c2 * zt : c1 * d[t] + c2 * zt;
        d[t] = dn;
        x[t] = assign ? dn : x[t] + dn;
    }
}

inline unsigned grid_for(long long n) { return (unsigned)((n + kThreads - 1) / kThreads); }

// The generated solve maps 128 blocks to a thread block; the block list is padded to a multiple
// of it with zero-length blocks (mlir_ir._lines_solve).
constexpr long long kSolvePad = 128;

// A reproducible value in [-1, 1) for index i (the requested-update check).
struct RandomValue {
    unsigned long long seed;
    __host__ __device__ double operator()(long long i) const
    {
        const unsigned long long h = halo_detail::splitmix64(seed * 0x9e3779b97f4a7c15ULL ^ (unsigned long long)i);
        return (double)(h >> 11) * 0x1.0p-52 - 1.0;
    }
};

// 1 when copy i of d or of x differs in its bits between the two runs (NaN or -0 included).
struct BitsDiffer {
    const double *d0, *d1, *x0, *x1;
    __host__ __device__ static unsigned long long bits(double v)
    {
        unsigned long long b;
        memcpy(&b, &v, sizeof b);
        return b;
    }
    __host__ __device__ long long operator()(long long i) const
    {
        return bits(d0[i]) != bits(d1[i]) || bits(x0[i]) != bits(x1[i]) ? 1 : 0;
    }
};

// |a - b| at the counting copies of free nodes (src[t] == t), 0 elsewhere; a value that is
// not finite gives 1e300, so it fails any tolerance.
struct CountedDifference {
    const int* src;
    const double *a, *b;
    __host__ __device__ double operator()(long long t) const
    {
        if (src[t] != t) return 0.0;
        const double d = a[t] - b[t];
        return d == d && d - d == 0.0 ? (d < 0 ? -d : d) : 1e300;
    }
};

// |a| at the counting copies of free nodes, 0 elsewhere.
struct CountedAbs {
    const int* src;
    const double* a;
    __host__ __device__ double operator()(long long t) const
    {
        if (src[t] != t) return 0.0;
        const double v = a[t];
        return v == v && v - v == 0.0 ? (v < 0 ? -v : v) : 1e300;
    }
};

}  // namespace line_detail

// The three passes of a smoothing step generated by MARSIR (marsir::LinesPtx,
// mars_marsir_lines.hpp), set with NodeLines::set_kernels; without them the hand kernels run.
// Both forms are kept. residual: s = DSS(b - y) (y null: b) on the listed elements' copies;
// solve: the block solves on the padded layout, ahead 0 or the depth of solve_ahead_kernel;
// update: kind 0 first step with x = 0, 1 first step, 2 later step, z read at each copy's
// counting copy src (update_kernel).
struct LineKernels {
    virtual ~LineKernels() = default;
    virtual void residual(const double* b, const double* y, const double* ghost, const ElementList& set, double* s,
                          cudaStream_t stream) = 0;
    virtual void solve(const double* L, const long long* copy, long long slots, const int* len,
                       const long long* warp_off, long long blocks, const double* s, double* z, int ahead,
                       cudaStream_t stream) = 0;
    virtual void update(int kind, const double* z, const double* ghost, const int* src, const ElementList& set,
                        double* d, double* x, double c1, double c2, cudaStream_t stream) = 0;
};

// The node-line smoother at degree P on one rank's tables. G: the level's stored geometry
// (line_matrices_kernel); B, DB: its GLL basis and derivative at the Gauss points (Q x n, on
// the device); diag: the assembled diagonal on every copy; halo: the level's exchange (null on
// one rank).
template <int P>
class NodeLines {
    static constexpr int n = P + 1, n2 = n * n, n3 = n2 * n, NP = n * (n + 1) / 2;

public:
    NodeLines(const ElementLines& lines, const UnstructuredTopology& T, UnstructuredHalo* halo, const double* G,
              const double* B, const double* DB, const double* diag, MPI_Comm comm, cudaStream_t stream,
              int max_block = 0, int warp_rows = 0, int ahead = 0)
        : T_(view(T)), halo_(halo), local_(T.local), stream_(stream), ahead_(ahead)
    {
        using namespace line_detail;
        using thrust::raw_pointer_cast;
        int rank = 0;
        MARS_CELLWISE_MPI(MPI_Comm_rank(comm, &rank));
        const long long copies = local_ * n3;
        if (T.elements * n3 >= 0x7fffffffLL) {   // src holds local and ghost copy indices as int
            fprintf(stderr, "node lines: %lld copies on rank %d exceed an int\n", T.elements * n3, rank);
            MPI_Abort(comm, 1);
        }
        if ((ahead != 0 && ahead != 2 && ahead != 4 && ahead != 8) || (ahead > 0 && warp_rows > 0)) {
            fprintf(stderr, "node lines: ahead %d (0, 2, 4 or 8, not with warp_rows) on rank %d\n", ahead, rank);
            MPI_Abort(comm, 1);
        }
        element_lines_ = lines.lines();
        longest_ = 0;
        for (long long l = 0; l < element_lines_; ++l)
            longest_ = std::max(longest_, lines.start[l + 1] - lines.start[l]);
        std::vector<int> axis(local_, 0);
        for (size_t m = 0; m < lines.elem.size(); ++m) axis[lines.elem[m]] = lines.code[m] & 3;
        thrust::device_vector<int> d_start(lines.start), d_elem(lines.elem), d_axis(axis), d_face(lines.face_elem),
            d_edge_start(lines.edge_start), d_edge(lines.edge_elem);
        thrust::device_vector<unsigned char> d_code(lines.code), d_face_code(lines.face_code),
            d_edge_code(lines.edge_code);
        const int* start = raw_pointer_cast(d_start.data());
        const int* elem = raw_pointer_cast(d_elem.data());
        const unsigned char* code = raw_pointer_cast(d_code.data());

        // Every copy's counting copy (src_, for the update), and from it the nodes this rank owns.
        thrust::device_vector<double> flag(copies);
        src_.resize(copies);
        if (local_ > 0) {
            static const int grid = resident_grid(counting_flag_kernel<P>);
            counting_flag_kernel<P><<<grid, kThreads, 0, stream_>>>(raw_pointer_cast(flag.data()), T_,
                                                                    ElementList{nullptr, local_});
            MARS_CELLWISE_CK(cudaGetLastError());
        }
        const double* fl = raw_pointer_cast(flag.data());
        int* sp = raw_pointer_cast(src_.data());
        run_unstructured_pass(halo_, local_, fl, nullptr, stream_, [&](const ElementList& set, const double* ghost, int) {
            static const int grid = resident_grid(source_kernel<P>);
            source_kernel<P><<<grid, kThreads, 0, stream_>>>(fl, ghost, sp, T_, set);
            MARS_CELLWISE_CK(cudaGetLastError());
            return grid;
        });
        thrust::device_vector<long long> own(copies);
        if (copies > 0)
            owner_kernel<<<grid_for(copies), kThreads, 0, stream_>>>(sp, raw_pointer_cast(own.data()), copies);
        MARS_CELLWISE_CK(cudaGetLastError());
        MARS_CELLWISE_CK(cudaStreamSynchronize(stream_));
        flag.clear(), flag.shrink_to_fit();

        // Every element's matrices along its thin axis.
        thrust::device_vector<double> M(local_ * n2 * NP);
        if (local_ > 0)
            line_matrices_kernel<P><<<grid_for(local_ * n2), kThreads, 0, stream_>>>(
                G, raw_pointer_cast(d_axis.data()), B, DB, local_, raw_pointer_cast(M.data()));
        MARS_CELLWISE_CK(cudaGetLastError());

        // Claims, rows and blocks per chain.
        const long long chains = element_lines_ * n2;
        const int cap = max_block > 0 ? max_block : INT_MAX;
        thrust::device_vector<unsigned long long> claim(copies, ~0ULL);
        thrust::device_vector<long long> rows(chains), runs(chains), row_off(chains), run_off(chains);
        if (chains > 0) {
            claim_kernel<P><<<grid_for(chains), kThreads, 0, stream_>>>(start, elem, code, raw_pointer_cast(own.data()),
                                                                        raw_pointer_cast(claim.data()), chains);
            count_kernel<P><<<grid_for(chains), kThreads, 0, stream_>>>(
                start, elem, code, raw_pointer_cast(own.data()), raw_pointer_cast(claim.data()), chains, cap,
                raw_pointer_cast(rows.data()), raw_pointer_cast(runs.data()));
        }
        MARS_CELLWISE_CK(cudaGetLastError());
        const auto policy = gpuPar.on(stream_);
        thrust::exclusive_scan(policy, rows.begin(), rows.end(), row_off.begin());
        thrust::exclusive_scan(policy, runs.begin(), runs.end(), run_off.begin());
        // Element reads below copy on the default stream, which does not wait for stream_.
        MARS_CELLWISE_CK(cudaStreamSynchronize(stream_));
        rows_ = chains > 0 ? (long long)row_off.back() + (long long)rows.back() : 0;
        blocks_ = chains > 0 ? (long long)run_off.back() + (long long)runs.back() : 0;

        thrust::device_vector<long long> row_copy(rows_), block_row(blocks_);
        thrust::device_vector<int> block_len(blocks_), bad(1, 0);
        thrust::device_vector<double> A(rows_ * (P + 1), 0.0);
        const LineNeighbours nb{raw_pointer_cast(d_face.data()),      raw_pointer_cast(d_edge_start.data()),
                                raw_pointer_cast(d_edge.data()),      raw_pointer_cast(d_face_code.data()),
                                raw_pointer_cast(d_edge_code.data()), G,
                                B,                                    DB};
        if (chains > 0)
            build_kernel<P><<<grid_for(chains), kThreads, 0, stream_>>>(
                start, elem, code, raw_pointer_cast(own.data()), raw_pointer_cast(claim.data()),
                raw_pointer_cast(M.data()), nb, diag, raw_pointer_cast(row_off.data()), raw_pointer_cast(run_off.data()),
                chains, cap, raw_pointer_cast(row_copy.data()), raw_pointer_cast(block_row.data()),
                raw_pointer_cast(block_len.data()), raw_pointer_cast(A.data()), raw_pointer_cast(bad.data()));
        MARS_CELLWISE_CK(cudaGetLastError());
        MARS_CELLWISE_CK(cudaStreamSynchronize(stream_));
        if (bad[0]) {
            fprintf(stderr, "node lines: a block matrix is not positive definite (rank %d)\n", rank);
            MPI_Abort(comm, 1);
        }

        // Interleave the blocks by warps of similar length.
        thrust::device_vector<int> order(blocks_), keys(block_len);
        thrust::sequence(policy, order.begin(), order.end());
        thrust::stable_sort_by_key(policy, keys.begin(), keys.end(), order.begin(), thrust::greater<int>());
        MARS_CELLWISE_CK(cudaStreamSynchronize(stream_));
        const long long warps = (blocks_ + 31) / 32;
        padded_ = (blocks_ + kSolvePad - 1) / kSolvePad * kSolvePad;
        std::vector<long long> h_off(padded_ / 32 + 1, 0);
        {
            std::vector<int> h_keys(keys.size());
            thrust::copy(keys.begin(), keys.end(), h_keys.begin());
            // Blocks of at least warp_rows rows are solved by a warp each, rounded up to the
            // generated solve's 128 blocks so the rest starts on its boundary.
            long long count = 0;
            if (warp_rows > 0)
                while (count < blocks_ && h_keys[count] >= warp_rows) ++count;
            warp_blocks_ = std::min((count + kSolvePad - 1) / kSolvePad * kSolvePad, padded_);
            std::vector<long long> h_group(warp_blocks_ + 1, 0);
            for (long long q = 0; q < warp_blocks_; ++q)
                h_group[q + 1] = h_group[q] + (q < blocks_ ? (h_keys[q] + 31) / 32 : 0);
            warp_groups_ = h_group[warp_blocks_];
            group_ = h_group;
            for (long long w = 0; w < warps; ++w)
                h_off[w + 1] = h_off[w] + (w < warp_blocks_ / 32 ? 0 : h_keys[w * 32]);
            mean_ = blocks_ > 0 ? (double)rows_ / (double)blocks_ : 0.0;
            longest_block_ = blocks_ > 0 ? h_keys[0] : 0;
            for (int len : h_keys) {
                int bin = 0;
                while (bin + 1 < kLengthBins && len > (64 << bin)) ++bin;
                ++length_bins_[bin];
            }
        }
        slots_ = h_off[warps];
        for (long long w = warps; w < padded_ / 32; ++w) h_off[w + 1] = slots_;   // the padding: no rows
        warp_off_ = h_off;
        L_.assign(slots_ * 32 * (P + 1), 0.0);
        copy_.assign(slots_ * 32, -1);
        len_.assign(padded_, 0);
        if (blocks_ > warp_blocks_)
            interleave_kernel<P><<<grid_for(blocks_ - warp_blocks_), kThreads, 0, stream_>>>(
                raw_pointer_cast(order.data()), raw_pointer_cast(block_row.data()), raw_pointer_cast(block_len.data()),
                raw_pointer_cast(warp_off_.data()), raw_pointer_cast(A.data()), raw_pointer_cast(row_copy.data()),
                warp_blocks_, blocks_, raw_pointer_cast(L_.data()), raw_pointer_cast(copy_.data()),
                raw_pointer_cast(len_.data()));
        MARS_CELLWISE_CK(cudaGetLastError());
        WL_.assign(warp_groups_ * 32 * (P + 1), 0.0);
        wcopy_.assign(warp_groups_ * 32, -1);
        wlen_.assign(warp_blocks_, 0);
        const long long warp_real = std::min(warp_blocks_, blocks_);
        if (warp_real > 0)
            interleave_warp_kernel<P><<<grid_for(warp_real), kThreads, 0, stream_>>>(
                raw_pointer_cast(order.data()), raw_pointer_cast(block_row.data()), raw_pointer_cast(block_len.data()),
                raw_pointer_cast(group_.data()), raw_pointer_cast(A.data()), raw_pointer_cast(row_copy.data()),
                warp_real, raw_pointer_cast(WL_.data()), raw_pointer_cast(wcopy_.data()),
                raw_pointer_cast(wlen_.data()));
        MARS_CELLWISE_CK(cudaGetLastError());
        s_.assign(copies, 0.0);
        z_.assign(copies, 0.0);
        MARS_CELLWISE_CK(cudaStreamSynchronize(stream_));
    }

    // One Chebyshev step with this smoother in place of Jacobi: z = lines(DSS(b - y)) (y null:
    // b), d = c1 d + c2 z (first: c2 z), x = d when assign, else x += d. Its three passes are
    // also callable one by one (the driver times them).
    void step(const double* b, const double* y, double* d, double* x, double c1, double c2, bool first,
              bool assign) const
    {
        residual(b, y);
        solve();
        update(d, x, c1, c2, first, assign);
    }

    // s = DSS(b - y) on the counting copies.
    void residual(const double* b, const double* y) const
    {
        using namespace line_detail;
        double* s = const_cast<double*>(thrust::raw_pointer_cast(s_.data()));
        auto launch = [&](const ElementList& set, const double* ghost, int) {
            static const int grid = resident_grid(residual_kernel<P>);
            if (gen_) {
                gen_->residual(b, y, ghost, set, s, stream_);
                return 0;
            }
            residual_kernel<P><<<grid, kThreads, 0, stream_>>>(b, y, ghost, s, T_, set);
            MARS_CELLWISE_CK(cudaGetLastError());
            return grid;
        };
        if (summed_)
            run_unstructured_pass(summed_, local_, b, y, stream_, launch);
        else
            run_unstructured_pass(halo_, local_, b, y, stream_, launch);
    }

    // z = the block solves of s, on the counting copies.
    void solve() const
    {
        using namespace line_detail;
        using thrust::raw_pointer_cast;
        const double* s = raw_pointer_cast(s_.data());
        double* z = const_cast<double*>(raw_pointer_cast(z_.data()));
        if (ahead_ > 0) {
            if (blocks_ == 0) return;
            const auto* L = raw_pointer_cast(L_.data());
            const auto* copy = raw_pointer_cast(copy_.data());
            const auto* len = raw_pointer_cast(len_.data());
            const auto* off = raw_pointer_cast(warp_off_.data());
            if (gen_) {
                gen_->solve(L, copy, slots_, len, off, padded_, s, z, ahead_, stream_);
                return;
            }
            const unsigned grid = grid_for(blocks_);
            if (ahead_ == 2)
                solve_ahead_kernel<P, 2><<<grid, kThreads, 0, stream_>>>(L, copy, len, off, s, z, blocks_);
            else if (ahead_ == 4)
                solve_ahead_kernel<P, 4><<<grid, kThreads, 0, stream_>>>(L, copy, len, off, s, z, blocks_);
            else
                solve_ahead_kernel<P, 8><<<grid, kThreads, 0, stream_>>>(L, copy, len, off, s, z, blocks_);
            MARS_CELLWISE_CK(cudaGetLastError());
            return;
        }
        // The long blocks (warps), then the rest from block warp_blocks_ on: offset len and
        // warp_off; warp_off holds absolute row slots, so L and copy stay.
        if (warp_blocks_ > 0)
            warp_solve_kernel<P><<<grid_for(warp_blocks_ * 32), kThreads, 0, stream_>>>(
                raw_pointer_cast(WL_.data()), raw_pointer_cast(wcopy_.data()), raw_pointer_cast(wlen_.data()),
                raw_pointer_cast(group_.data()), s, z, warp_blocks_);
        MARS_CELLWISE_CK(cudaGetLastError());
        const int* len = raw_pointer_cast(len_.data()) + warp_blocks_;
        const long long* warp_off = raw_pointer_cast(warp_off_.data()) + warp_blocks_ / 32;
        if (gen_) {
            if (padded_ > warp_blocks_)
                gen_->solve(raw_pointer_cast(L_.data()), raw_pointer_cast(copy_.data()), slots_, len, warp_off,
                            padded_ - warp_blocks_, s, z, 0, stream_);
            return;
        }
        if (blocks_ > warp_blocks_)
            solve_kernel<P><<<grid_for(blocks_ - warp_blocks_), kThreads, 0, stream_>>>(
                raw_pointer_cast(L_.data()), raw_pointer_cast(copy_.data()), len, warp_off, s, z,
                blocks_ - warp_blocks_);
        MARS_CELLWISE_CK(cudaGetLastError());
    }

    // z on every copy (read at its counting copy), then the Chebyshev update of d and x.
    void update(double* d, double* x, double c1, double c2, bool first, bool assign) const
    {
        using namespace line_detail;
        const double* z = thrust::raw_pointer_cast(z_.data());
        const int* src = thrust::raw_pointer_cast(src_.data());
        const long long local_values = local_ * n3;
        auto launch = [&](const ElementList& set, const double* ghost, int) {
            if (gen_) {
                gen_->update(first ? (assign ? 0 : 1) : 2, z, ghost, src, set, d, x, c1, c2, stream_);
                return 0;
            }
            const unsigned grid = set.count > 0 ? grid_for(set.count * n3) : 1;
            if (first)
                update_kernel<true, n3><<<grid, kThreads, 0, stream_>>>(z, ghost, src, d, x, c1, c2, assign,
                                                                        local_values, set);
            else
                update_kernel<false, n3><<<grid, kThreads, 0, stream_>>>(z, ghost, src, d, x, c1, c2, assign,
                                                                         local_values, set);
            MARS_CELLWISE_CK(cudaGetLastError());
            return (int)grid;
        };
        if (requested_)
            run_unstructured_pass(requested_.get(), local_, z, nullptr, stream_, launch);
        else
            run_unstructured_pass(halo_, local_, z, nullptr, stream_, launch);
    }

    // The update exchanges only the ghost copies it reads (one counting copy per node) instead
    // of every copy of the shared nodes. Same values in the slots it reads, so the same bits.
    void request_update_copies()
    {
        if (halo_ && !requested_)
            requested_ = std::make_unique<RequestedHalo>(*halo_, thrust::raw_pointer_cast(src_.data()), local_ * n3,
                                                         stream_);
    }
    const RequestedHalo* requested_halo() const { return requested_.get(); }

    // The residual exchanges one summed value per (rank, shared node), sent to the rank that
    // counts the node (SummedHalo, built on this level's halo; null: the full exchange). The
    // residual is read at counting copies only, where it changes in its rounding.
    void use_summed_residual(SummedHalo* summed) { summed_ = halo_ ? summed : nullptr; }
    const SummedHalo* summed_halo() const { return summed_; }

    // residual() through the summed exchange against the full one, from random b and y, with
    // every ghost value poisoned (NaN) before each summed exchange, compared at the counting
    // copies of free nodes (src[t] == t), the copies the block solves read; with and without
    // y. Returns the largest difference over the ranks (NaN if any compared value is not
    // finite). hand: the hand kernels even when generated ones are set. Leaves s arbitrary
    // (each step rewrites it) and the ghost values zero.
    double check_summed_residual(MPI_Comm comm, bool hand)
    {
        using namespace line_detail;
        double worst = 0.0;
        int rank = 0;
        MARS_CELLWISE_MPI(MPI_Comm_rank(comm, &rank));
        if (summed_) {
            LineKernels* gen = gen_;
            if (hand) gen_ = nullptr;
            const long long copies = local_ * n3;
            thrust::device_vector<double> b(copies), y(copies), reference(copies);
            const auto it = thrust::counting_iterator<long long>(0);
            thrust::transform(thrust::device, it, it + copies, b.begin(), RandomValue{4 + 2ULL * (unsigned)rank});
            thrust::transform(thrust::device, it, it + copies, y.begin(), RandomValue{5 + 2ULL * (unsigned)rank});
            for (int variant = 0; variant < 2; ++variant) {
                const double* yv = variant ? thrust::raw_pointer_cast(y.data()) : nullptr;
                SummedHalo* summed = summed_;
                summed_ = nullptr;
                thrust::fill(thrust::device, s_.begin(), s_.end(), 0.0);
                MARS_CELLWISE_CK(cudaDeviceSynchronize());
                residual(thrust::raw_pointer_cast(b.data()), yv);
                MARS_CELLWISE_CK(cudaStreamSynchronize(stream_));
                thrust::copy(thrust::device, s_.begin(), s_.end(), reference.begin());
                summed_ = summed;
                thrust::fill(thrust::device, s_.begin(), s_.end(), 0.0);
                MARS_CELLWISE_CK(cudaDeviceSynchronize());
                summed_->fill_ghost(0xff, stream_);
                residual(thrust::raw_pointer_cast(b.data()), yv);
                MARS_CELLWISE_CK(cudaStreamSynchronize(stream_));
                worst = std::max(worst, mars::transformReduce(
                                            it, it + copies,
                                            CountedDifference{thrust::raw_pointer_cast(src_.data()),
                                                              thrust::raw_pointer_cast(reference.data()),
                                                              thrust::raw_pointer_cast(s_.data())},
                                            0.0, thrust::maximum<double>()));
            }
            summed_->fill_ghost(0, stream_);
            MARS_CELLWISE_CK(cudaStreamSynchronize(stream_));
            gen_ = gen;
        }
        MARS_CELLWISE_MPI(MPI_Allreduce(MPI_IN_PLACE, &worst, 1, MPI_DOUBLE, MPI_MAX, comm));
        return worst;
    }

    // update() through the requested exchange against the full one, from random z, d and x,
    // with every ghost value poisoned (NaN) before each requested exchange: the number of
    // copies of d or x whose bits differ, summed over the ranks. Three variants (first step
    // with assign, first step adding to x, later step). hand: the hand kernels even when generated ones
    // are set. Leaves z arbitrary (solve() rewrites it) and the ghost values zero, as built.
    long long check_requested_update(MPI_Comm comm, bool hand)
    {
        using namespace line_detail;
        long long differ = 0;
        if (requested_) {
            LineKernels* gen = gen_;
            if (hand) gen_ = nullptr;
            const long long copies = local_ * n3;
            thrust::device_vector<double> d0(copies), x0(copies);
            const auto it = thrust::counting_iterator<long long>(0);
            thrust::transform(thrust::device, it, it + copies, z_.begin(), RandomValue{1});
            thrust::transform(thrust::device, it, it + copies, d0.begin(), RandomValue{2});
            thrust::transform(thrust::device, it, it + copies, x0.begin(), RandomValue{3});
            thrust::device_vector<double> d1(d0), x1(x0);
            MARS_CELLWISE_CK(cudaDeviceSynchronize());
            for (int variant = 0; variant < 3; ++variant) {
                const bool first = variant != 2;
                const bool assign = variant == 0;
                auto requested = std::move(requested_);
                update(thrust::raw_pointer_cast(d0.data()), thrust::raw_pointer_cast(x0.data()), 0.75, -1.25, first,
                       assign);
                requested_ = std::move(requested);
                requested_->fill_ghost(0xff, stream_);
                update(thrust::raw_pointer_cast(d1.data()), thrust::raw_pointer_cast(x1.data()), 0.75, -1.25, first,
                       assign);
                MARS_CELLWISE_CK(cudaStreamSynchronize(stream_));
                differ += mars::transformReduce(
                    it, it + copies,
                    BitsDiffer{thrust::raw_pointer_cast(d0.data()), thrust::raw_pointer_cast(d1.data()),
                               thrust::raw_pointer_cast(x0.data()), thrust::raw_pointer_cast(x1.data())},
                    0LL, thrust::plus<long long>());
            }
            requested_->fill_ghost(0, stream_);
            MARS_CELLWISE_CK(cudaStreamSynchronize(stream_));
            gen_ = gen;
        }
        MARS_CELLWISE_MPI(MPI_Allreduce(MPI_IN_PLACE, &differ, 1, MPI_LONG_LONG, MPI_SUM, comm));
        return differ;
    }

    long long element_lines() const { return element_lines_; }
    int longest() const { return longest_; }
    long long blocks() const { return blocks_; }
    long long rows() const { return rows_; }
    double mean_rows() const { return mean_; }
    long long slots() const { return slots_; }   // padded row slots per lane
    long long warp_blocks() const { return warp_blocks_; }

    // solve() here and in other (the same lines, other warp_rows or ahead) from the same random s: the
    // largest |z - z_other| at the counting copies of free nodes, over the largest |z_other|,
    // the maximum over the ranks.
    double compare_solve(const NodeLines& other, MPI_Comm comm) const
    {
        using namespace line_detail;
        const long long copies = local_ * n3;
        const auto it = thrust::counting_iterator<long long>(0);
        int rank = 0;
        MARS_CELLWISE_MPI(MPI_Comm_rank(comm, &rank));
        auto& s = const_cast<thrust::device_vector<double>&>(s_);
        auto& so = const_cast<thrust::device_vector<double>&>(other.s_);
        thrust::transform(thrust::device, it, it + copies, s.begin(), RandomValue{7 + 2ULL * (unsigned)rank});
        thrust::copy(thrust::device, s.begin(), s.end(), so.begin());
        MARS_CELLWISE_CK(cudaDeviceSynchronize());
        solve();
        other.solve();
        MARS_CELLWISE_CK(cudaDeviceSynchronize());
        const double* src_z = thrust::raw_pointer_cast(z_.data());
        const double* ref_z = thrust::raw_pointer_cast(other.z_.data());
        const int* src = thrust::raw_pointer_cast(src_.data());
        double v[2] = {mars::transformReduce(it, it + copies, CountedDifference{src, src_z, ref_z}, 0.0,
                                             thrust::maximum<double>()),
                       mars::transformReduce(it, it + copies, CountedAbs{src, ref_z}, 0.0,
                                             thrust::maximum<double>())};
        MARS_CELLWISE_MPI(MPI_Allreduce(MPI_IN_PLACE, v, 2, MPI_DOUBLE, MPI_MAX, comm));
        return v[1] > 0.0 ? v[0] / v[1] : v[0];
    }
    // Rows of the longest block, and block counts by length: <= 64, <= 128, ..., <= 1024, more.
    int longest_block() const { return longest_block_; }
    static constexpr int kLengthBins = 6;
    const std::array<long long, kLengthBins>& length_bins() const { return length_bins_; }

    // The generated passes (null: the hand kernels).
    void set_kernels(LineKernels* kernels) { gen_ = kernels; }

private:
    TopologyView T_;
    UnstructuredHalo* halo_;
    long long local_;
    cudaStream_t stream_;
    long long element_lines_ = 0, blocks_ = 0, rows_ = 0, slots_ = 0;
    int longest_ = 0, longest_block_ = 0;
    std::array<long long, kLengthBins> length_bins_{};
    double mean_ = 0.0;
    thrust::device_vector<double> L_, s_, z_;
    thrust::device_vector<long long> copy_, warp_off_;
    thrust::device_vector<int> len_, src_;
    long long padded_ = 0;   // blocks_ rounded up to kSolvePad
    // The first warp_blocks_ sorted blocks, solved by warps (WarpBlock layout, warp_groups_ groups).
    long long warp_blocks_ = 0, warp_groups_ = 0;
    thrust::device_vector<double> WL_;
    thrust::device_vector<long long> wcopy_, group_;
    thrust::device_vector<int> wlen_;
    LineKernels* gen_ = nullptr;
    int ahead_ = 0;   // > 0: solve_ahead_kernel with that depth, or its generated form (set_kernels)
    std::unique_ptr<RequestedHalo> requested_;
    SummedHalo* summed_ = nullptr;
};

}  // namespace cellwise
}  // namespace mars
