#pragma once
#include "backend/distributed/unstructured/fem/mars_ho_dof_handler_tet.hpp"
#include "backend/distributed/unstructured/fem/mars_ho_laplacian_tet.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace tet_solve
{
using Real    = std::vector<double>;
using Indices = std::vector<int>;

// A rank owns a z slab and keeps the incident layer of tetrahedra from each neighbour.
// The mesh has homogeneous Dirichlet data at x=0,1 and natural data on its other faces.
struct Mesh
{
    int n, lo, hi, owned, first_row, rows, total_rows;
    int neighbours[2], send_start[2], receive_start[2], slab;
    std::vector<long long> ids;
    Indices corners;
    std::vector<std::array<double, 3>> xyz;
    mars::fem::HoTetOps<double> op       = mars::fem::buildHoTetOps<double>(3);
    mars::fem::HoTetNodal<double> nodes  = mars::fem::buildHoTetNodal(op);
    mars::fem::HoTetNodal<double> linear = mars::fem::buildHoTetNodal(mars::fem::buildHoTetOps<double>(1));
    mars::fem::HoTetDofHandler fine, coarse;
    std::array<Real, 6> metric, stiffness;
    Real transfer, rhs, exact, diagonal;
    Indices owner_slot;
    std::vector<std::map<int, double>> coarse_matrix;
    double lambda_max = 0;

    Mesh(int cells, int rank, int ranks)
        : n(cells)
    {
        if (n < 2 || n < ranks || n > std::numeric_limits<int>::max() / 120 / n / n)
            throw std::invalid_argument("mesh needs at least one slab per rank and 32-bit local test indexing");
        lo               = n * rank / ranks;
        hi               = n * (rank + 1) / ranks;
        slab             = 6 * n * n;
        owned            = (hi - lo) * slab;
        neighbours[0]    = rank - 1;
        neighbours[1]    = (rank + 1 < ranks ? rank + 1 : -1);
        send_start[0]    = 0;
        send_start[1]    = owned - slab;
        receive_start[0] = owned;
        receive_start[1] = owned + (rank ? slab : 0);
        const int zmin = std::max(0, lo - 1), zmax = std::min(n, hi + 1);
        for (int z = zmin; z <= zmax; ++z)
            for (int y = 0; y <= n; ++y)
                for (int x = 0; x <= n; ++x)
                    xyz.push_back({double(x) / n, double(y) / n, double(z) / n});
        auto layer = [&](int z)
        {
            for (int y = 0; y < n; ++y)
                for (int x = 0; x < n; ++x)
                {
                    std::array<int, 3> perm{0, 1, 2};
                    int orientation = 0;
                    do
                    {
                        int v[3] = {x, y, z};
                        for (int k = 0; k < 4; ++k)
                        {
                            corners.push_back(((v[2] - zmin) * (n + 1) + v[1]) * (n + 1) + v[0]);
                            if (k < 3) ++v[perm[k]];
                        }
                        ids.push_back(((static_cast<long long>(z) * n + y) * n + x) * 6 + orientation++);
                    } while (std::next_permutation(perm.begin(), perm.end()));
                }
        };
        for (int z = lo; z < hi; ++z)
            layer(z);
        if (lo) layer(lo - 1);
        if (hi < n) layer(hi);
        fine.buildHost(corners, xyz, nodes);
        coarse.buildHost(corners, xyz, linear);
        const int plane = (n - 1) * (n + 1);
        first_row       = lo * plane;
        rows            = (hi - lo + (hi == n)) * plane;
        total_rows      = (n + 1) * plane;
        owner_slot.assign(rows, -1);
        coarse_matrix.resize(rows);
        transfer.resize(20 * 4);
        for (int i = 0; i < 20; ++i)
            for (int j = 0; j < 4; ++j)
            {
                const auto b = nodes.bary[i], c = linear.bary[j];
                transfer[4 * i + j] = (c[0] ? b[0] : c[1] ? b[1] : c[2] ? b[2] : 3 - b[0] - b[1] - b[2]) / 3.;
            }
        // Exact cubic quadrature for the constant forcing f=2. This load is independent of K*u.
        Real load(20);
        for (int i = 0; i < 20; ++i)
        {
            const auto b       = nodes.bary[i];
            const int alpha[4] = {3 - b[0] - b[1] - b[2], b[0], b[1], b[2]};
            for (int q = 0; q < 5; ++q)
            {
                double phi = 1.;
                for (int a = 0; a < 4; ++a)
                {
                    const double w = q == 4 ? .25 : (a == q ? .5 : 1. / 6);
                    for (int k = 0; k < alpha[a]; ++k)
                        phi *= (3 * w - k) / (k + 1.);
                }
                load[i] += (q == 4 ? -.8 : .45) * phi / (3. * n * n * n);
            }
        }
        for (int s = 0; s < 6; ++s)
        {
            double x[4][3];
            for (int a = 0; a < 4; ++a)
                for (int j = 0; j < 3; ++j)
                    x[a][j] = xyz[corners[4 * s + a]][j];
            metric[s] = mars::fem::computeHoTetMetric(x, op);
            stiffness[s].resize(400);
            for (int j = 0; j < 20; ++j)
            {
                double u[20]{}, v[20];
                u[j] = 1.;
                mars::fem::applyHoLaplacianTetElementNodal(op, nodes, metric[s].data(), u, v);
                for (int i = 0; i < 20; ++i)
                    stiffness[s][20 * i + j] = v[i];
            }
            for (int i = 0; i < 20; ++i)
            {
                double sum = 0.;
                for (int j = 0; j < 20; ++j)
                    sum += std::abs(stiffness[s][20 * i + j]);
                lambda_max = std::max(lambda_max, sum / stiffness[s][21 * i]);
            }
        }
        // Assemble the P1 tet operator independently and check the Galerkin identity P^T K3 P.
        auto p1 = mars::fem::buildHoTetOps<double>(1);
        std::array<std::array<double, 16>, 6> k1{};
        for (int s = 0; s < 6; ++s)
        {
            double x[4][3];
            for (int a = 0; a < 4; ++a)
                for (int j = 0; j < 3; ++j)
                    x[a][j] = xyz[corners[4 * s + a]][j];
            auto g = mars::fem::computeHoTetMetric(x, p1);
            for (int j = 0; j < 4; ++j)
            {
                double u[4]{}, v[4];
                u[j] = 1.;
                mars::fem::applyHoLaplacianTetElementNodal(p1, linear, g.data(), u, v);
                for (int i = 0; i < 4; ++i)
                {
                    double projected = 0.;
                    for (int k = 0; k < 20; ++k)
                        for (int l = 0; l < 20; ++l)
                            projected += transfer[4 * k + i] * stiffness[s][20 * k + l] * transfer[4 * l + j];
                    if (std::abs(projected - v[i]) > 1e-11 / n) throw std::runtime_error("P1 Galerkin identity failed");
                    k1[s][4 * i + j] = v[i];
                }
            }
        }
        auto id = [&](int e, int j)
        {
            auto pos = coarse.dofPos[coarse.elemDof[4 * e + j]];
            int x = std::lround(pos[0] * n), y = std::lround(pos[1] * n), z = std::lround(pos[2] * n);
            return (x == 0 || x == n) ? -1 : z * plane + y * (n - 1) + x - 1;
        };
        rhs.resize(20 * owned);
        exact.resize(rhs.size());
        diagonal.resize(rhs.size());
        for (int e = 0; e < static_cast<int>(ids.size()); ++e)
        {
            int s = e % 6;
            if (e < owned)
                for (int i = 0; i < 20; ++i)
                {
                    const double x       = fine.dofPos[fine.elemDof[20 * e + i]][0];
                    bool free            = x > 0 && x < 1. - 1e-12;
                    rhs[20 * e + i]      = free ? load[i] : 0.;
                    exact[20 * e + i]    = free ? x * (1 - x) : 0.;
                    diagonal[20 * e + i] = free ? stiffness[s][21 * i] : 0.;
                }
            for (int i = 0; i < 4; ++i)
            {
                const int row = id(e, i) - first_row;
                if (row < 0 || row >= rows) continue;
                if (e < owned && owner_slot[row] < 0) owner_slot[row] = 4 * e + i;
                for (int j = 0; j < 4; ++j)
                {
                    const int col = id(e, j);
                    if (col >= 0) coarse_matrix[row][col] += k1[s][4 * i + j];
                }
            }
        }
        if (std::find(owner_slot.begin(), owner_slot.end(), -1) != owner_slot.end())
            throw std::runtime_error("missing P1 owner");
    }
};
} // namespace tet_solve
