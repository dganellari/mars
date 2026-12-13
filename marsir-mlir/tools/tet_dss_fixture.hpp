#pragma once

#include "../../backend/distributed/unstructured/fem/mars_ho_dof_handler_tet.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>
#include <tuple>
#include <vector>

#ifdef MIR_TET_DSS_MPI
#include <mpi.h>
#endif

namespace tet_dss_test
{

using Tet     = std::array<int, 4>;
using Point   = std::array<int, 3>;
using Buffer  = std::vector<double>;
using Indices = std::vector<int>;

struct Mesh
{
    std::vector<std::array<double, 3>> xyz{{0, 0, 0},  {2, 0, 0},  {0, 2, 0},  {0, 0, 2},  {0, 0, -2},
                                           {0, -2, 0}, {0, -2, 2}, {-2, 0, 0}, {-2, 2, 0}, {-2, 0, 2}};
    // The first pair shares a triangle, the third tet shares only its edge 0-1,
    // and the fourth shares only vertex 0 with the other three.
    std::vector<Tet> tets{{0, 1, 2, 3}, {0, 1, 2, 4}, {0, 1, 5, 6}, {0, 7, 8, 9}};
    std::array<int64_t, 4> id{4000000040LL, 4000000010LL, 4000000030LL, 4000000020LL};
    mars::fem::HoTetNodal<double> nodes;

    explicit Mesh(int p)
        : nodes(mars::fem::buildHoTetNodal(mars::fem::buildHoTetOps<double>(p)))
    {
    }

    Point point(int e, int n) const
    {
        auto b = nodes.bary[n];
        std::array<int, 4> w{nodes.P - b[0] - b[1] - b[2], b[0], b[1], b[2]};
        Point pos{};
        for (int a = 0; a < 4; ++a)
            for (int d = 0; d < 3; ++d)
                pos[d] += w[a] * static_cast<int>(xyz[tets[e][a]][d]);
        return pos;
    }

    double value(int e, int n) const
    {
        // At the shared origin, reordering the four additions can change the result.
        if (point(e, n) == Point{}) return std::array<double, 4>{1., 1e16, -1e16, 0.5}[e];
        return (1 + e) * 43. + n / 8.;
    }

    double minus(int e, int n) const { return (e + 1) * 0.25 + n / 16.; }
    double contribution(int e, int n, bool residual) const
    {
        return residual ? value(e, n) - minus(e, n) : value(e, n);
    }

    // Independent assembly using integer physical coordinates. It never reads
    // the numbering, star table or ghost indices passed to the generated kernel.
    std::map<Point, double> reference(bool residual) const
    {
        Indices order(tets.size());
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(), [&](int a, int b) { return id[a] < id[b]; });
        std::map<Point, double> sums;
        for (int e : order)
            for (int n = 0; n < nodes.Np; ++n)
                sums[point(e, n)] += contribution(e, n, residual);
        return sums;
    }
};

inline Indices owned(const Mesh& m, int rank, int ranks)
{
    Indices list;
    for (int e = static_cast<int>(m.tets.size()) - 1; e >= 0; --e)
        if (e % ranks == rank) list.push_back(e);
    return list;
}

inline Indices halo(const Mesh& m, const Indices& source, const Indices& destination)
{
    Indices list;
    for (int e : source)
    {
        bool shared = false;
        for (int f : destination)
            for (int v : m.tets[e])
                shared |= std::find(m.tets[f].begin(), m.tets[f].end(), v) != m.tets[f].end();
        if (shared) list.push_back(e);
    }
    return list;
}

struct Tables
{
    Indices row, offsets, entries;
};

// CPU reference for the three tables. The GPU builder uses two radix sorts.
inline Tables
host_tables(const mars::fem::HoTetDofHandler& handler, const std::vector<int64_t>& ids, const Indices&, const Mesh&)
{
    const auto& dofs = handler.elemDof;
    int np = handler.Np, num_dof = static_cast<int>(handler.numDof);
    Tables t{dofs, Indices(num_dof + 1), Indices(dofs.size())};
    std::iota(t.entries.begin(), t.entries.end(), 0);
    std::sort(t.entries.begin(), t.entries.end(),
              [&](int a, int b) { return std::tie(dofs[a], ids[a / np]) < std::tie(dofs[b], ids[b / np]); });
    for (int row : dofs)
        ++t.offsets[row + 1];
    std::partial_sum(t.offsets.begin(), t.offsets.end(), t.offsets.begin());
    return t;
}

template<class Build, class Apply>
void check(const Mesh& m, int rank, int ranks, Build build, Apply apply)
{
    int np     = m.nodes.Np;
    auto local = owned(m, rank, ranks), elements = local;
    std::vector<Indices> receives(ranks);
    for (int peer = 0; peer < ranks; ++peer)
        if (peer != rank)
        {
            receives[peer] = halo(m, owned(m, peer, ranks), local);
            elements.insert(elements.end(), receives[peer].begin(), receives[peer].end());
        }
    std::vector<int64_t> ids;
    Indices corners;
    for (int e : elements)
    {
        ids.push_back(m.id[e]);
        corners.insert(corners.end(), m.tets[e].begin(), m.tets[e].end());
    }
    mars::fem::HoTetDofHandler dofs;
    dofs.buildHost(corners, m.xyz, m.nodes);
    auto tables = build(dofs, ids, corners, m);
    Buffer values(local.size() * np), minus(values.size());
    for (size_t i = 0; i < local.size(); ++i)
        for (int n = 0; n < np; ++n)
        {
            values[i * np + n] = m.value(local[i], n);
            minus[i * np + n]  = m.minus(local[i], n);
        }
    for (bool residual : {false, true})
    {
        Buffer ghost;
        for (int peer = 0; peer < ranks; ++peer)
            if (!receives[peer].empty())
            {
                Buffer incoming(receives[peer].size() * np);
#ifdef MIR_TET_DSS_MPI
                Buffer send;
                for (int e : halo(m, local, owned(m, peer, ranks)))
                {
                    size_t i = std::find(local.begin(), local.end(), e) - local.begin();
                    for (int n = 0; n < np; ++n)
                        send.push_back(residual ? values[i * np + n] - minus[i * np + n] : values[i * np + n]);
                }
                MPI_Status status;
                MPI_Sendrecv(send.data(), static_cast<int>(send.size()), MPI_DOUBLE, peer, 0, incoming.data(),
                             static_cast<int>(incoming.size()), MPI_DOUBLE, peer, 0, MPI_COMM_WORLD, &status);
                int count;
                MPI_Get_count(&status, MPI_DOUBLE, &count);
                if (count != static_cast<int>(incoming.size())) throw std::runtime_error("short DSS halo");
#else
                for (size_t i = 0; i < receives[peer].size(); ++i)
                    for (int n = 0; n < np; ++n)
                        incoming[i * np + n] = m.contribution(receives[peer][i], n, residual);
#endif
                ghost.insert(ghost.end(), incoming.begin(), incoming.end());
            }
        auto sums = m.reference(residual);
        // Reverse the work list, then write only alternate elements, then none.
        Indices work(local.size());
        std::iota(work.rbegin(), work.rend(), 0);
        for (int pass = 0; pass < 3; ++pass)
        {
            if (pass == 1)
                work.erase(std::remove_if(work.begin(), work.end(), [](int i) { return i % 2 == 0; }), work.end());
            if (pass == 2) work.clear();
            Buffer out(values.size(), std::numeric_limits<double>::quiet_NaN());
            apply(values, ghost, minus, residual, work, tables, out);
            for (size_t i = 0; i < local.size(); ++i)
                for (int n = 0; n < np; ++n)
                {
                    const double want = sums.at(m.point(local[i], n)), got = out[i * np + n];
                    bool active = std::find(work.begin(), work.end(), static_cast<int>(i)) != work.end();
                    if (active ? std::memcmp(&got, &want, sizeof(double)) != 0 : !std::isnan(got))
                        throw std::runtime_error("incorrect DSS sum or write outside the requested elements");
                }
        }
    }
}

template<class Build, class Apply>
void run(int degree, int rank, int ranks, Build build, Apply apply)
{
    Mesh mesh(degree);
    mesh.tets.resize(2);
    std::array<int, 3> face{0, 1, 2};
    do
    {
        mesh.tets[1] = {face[0], 4, face[1], face[2]};
        check(mesh, rank, ranks, build, apply);
    } while (std::next_permutation(face.begin(), face.end()));
    Mesh stars(degree);
    check(stars, rank, ranks, build, apply);
}

} // namespace tet_dss_test
