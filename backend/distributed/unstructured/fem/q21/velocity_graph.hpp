#pragma once
#include "mesh.hpp"

namespace mars::fem::q21
{
struct VelocityRows
{
    int *head, *next, *node;
    double* weight;
    const double* conductance;
};

MARS_Q21_KERNEL void clear_heads(int n, int* head) { MARS_Q21_LOOP(i, n) head[i] = -1; }
MARS_Q21_KERNEL void incident_elements(Mesh m, VelocityRows rows)
{
    MARS_Q21_LOOP(k, 27 * m.ne)
    {
        const int i = m.v[k];
#ifdef __CUDACC__
        rows.next[k] = atomicExch(rows.head + i, k);
#else
        rows.next[k] = rows.head[i];
        rows.head[i] = k;
#endif
    }
}

// Use element-local axes. Different incident elements may number the same edge differently.
template<class Visitor>
MARS_Q21_DEV void for_panels(Mesh m, VelocityRows rows, int i, Visitor& visit)
{
    for (int k = rows.head[i]; k >= 0; k = rows.next[k])
    {
        const int e = k / 27, l = k % 27;
        for (int d = 0; d < 3; d++)
        {
            const int a = coord(l, d, 3), b = coord(l, (d + 1) % 3, 3), c = coord(l, (d + 2) % 3, 3);
            for (int side = 0; side < 2; side++)
            {
                const int face = a + side - 1;
                if (face < 0 || face >= 2) continue;
                int j = m.v[27 * e + index(3, d, face + side, b, c)];
                visit(j, rows.conductance[54 * e + 18 * d + 9 * face + 3 * b + c]);
            }
        }
    }
}

struct RowBuilder
{
    int n = 0, ids[6] = {};
    double weights[6] = {};
    MARS_Q21_DEV void operator()(int j, double w)
    {
        if (n > 6) return;
        int s = 0;
        while (s < n && ids[s] != j)
            ++s;
        if (s == n) ++n;
        if (s < 6)
        {
            ids[s] = j;
            weights[s] += w;
        }
    }
};

MARS_Q21_KERNEL void compact_rows(Mesh m, VelocityRows rows)
{
    MARS_Q21_LOOP(i, m.n)
    {
        RowBuilder row{};
        for_panels(m, rows, i, row);
        // Keep the full incidence list for nodes with extra neighbours.
        if (row.n > 6)
        {
            rows.node[i] = -1;
            continue;
        }
        for (int s = 0; s < 6; s++)
        {
            rows.node[s * m.n + i]   = s < row.n ? row.ids[s] : i;
            rows.weight[s * m.n + i] = row.weights[s];
        }
    }
}

struct VelocityGraph
{
    Buffer<int> head, next, node;
    Buffer<> weight;
    VelocityRows rows;
    VelocityGraph(Mesh m, const double* g)
        : head(m.n)
        , next(27 * m.ne)
        , node(6 * m.n)
        , weight(6 * m.n)
        , rows{head.p, next.p, node.p, weight.p, g}
    {
    }
    void setup(Mesh m)
    {
        MARS_Q21_RUN(clear_heads, m.n, m.n, head.p);
        MARS_Q21_RUN(incident_elements, 27 * m.ne, m, rows);
        MARS_Q21_RUN(compact_rows, m.n, m, rows);
    }
};

struct Flux
{
    const double* z;
    double x, sum;
    MARS_Q21_DEV void operator()(int j, double w) { sum += w * (x - z[j]); }
};

MARS_Q21_DEV double velocity_flux(Mesh m, VelocityRows rows, int i, const double* z)
{
    Flux flux{z, z[i], 0.};
    if (rows.node[i] < 0)
        for_panels(m, rows, i, flux);
    else
    {
        for (int s = 0; s < 6; s++)
        {
            const int slot = s * m.n + i;
            flux(rows.node[slot], rows.weight[slot]);
        }
    }
    return flux.sum;
}

MARS_Q21_KERNEL void gather_velocity(Mesh m,
                                     VelocityRows rows,
                                     const double* local_mass,
                                     const double* local_diag,
                                     const double* denominator,
                                     const double* r,
                                     const double* old,
                                     double* out,
                                     double omega)
{
    MARS_Q21_LOOP(k, 3 * m.n)
    {
        const int i = k % m.n;
        if (m.wall[i])
        {
            out[k] = 0.;
            continue;
        }
        // The owner adds these partial updates. Use each mass and diagonal
        // contribution once, even when several ranks share this node.
        const double x        = old[k];
        const double residual = local_mass[i] * (r[k] - x) - velocity_flux(m, rows, i, old + (k - i));
        out[k]                = ((local_mass[i] + local_diag[i]) * x + omega * residual) / denominator[i];
    }
}
} // namespace mars::fem::q21
