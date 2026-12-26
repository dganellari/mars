#pragma once
#include "mesh.hpp"

namespace mars::fem::q21
{
// Integrate the metric and transverse shapes once on the fixed mesh.
// At each of the nine transverse nodes the normal derivative and the
// interpolated value have separate coefficients. Keep both cross terms.
MARS_Q21_KERNEL void panel_weights(Mesh m, double* table)
{
    const int stride = 54 * m.ne;
    MARS_Q21_LOOP(k, stride)
    {
        const int e = k / 54, d = k / 18 % 3, a = k / 9 % 2, b = k / 3 % 3, c = k % 3;
        const int r = (d + 1) % 3, s = (d + 2) % 3;
        const double db = edge(b + 1) - edge(b), dc = edge(c + 1) - edge(c);
        double h[9] = {}, t[9] = {};
#ifdef __CUDA_ARCH__
#pragma unroll 1
#endif
        for (int q = 0; q < 16; ++q)
        {
            double xi[3];
            xi[d]           = edge(a + 1);
            xi[r]           = edge(b) + db * planes::abscissa(q / 4);
            xi[s]           = edge(c) + dc * planes::abscissa(q % 4);
            const Metric g  = metric(m, e, xi);
            const double w  = db * dc * planes::weight(q / 4) * planes::weight(q % 4) / g.det;
            const double Gd = w * dot(g.area[d], g.area[d]);
            const double Gr = w * dot(g.area[d], g.area[r]);
            const double Gs = w * dot(g.area[d], g.area[s]);
#ifdef __CUDA_ARCH__
#pragma unroll
#endif
            for (int i = 0; i < 9; ++i)
            {
                const double u = shape2(i / 3, xi[r]), v = shape2(i % 3, xi[s]);
                h[i] += Gd * u * v;
                t[i] += Gr * grad2(i / 3, xi[r]) * v + Gs * u * grad2(i % 3, xi[s]);
            }
        }
        for (int i = 0; i < 9; ++i)
        {
            table[i * stride + k]       = h[i];
            table[(i + 9) * stride + k] = t[i];
        }
    }
}

struct FaceValues
{
    Vec normal[54], value[54];
};
MARS_Q21_DEV void evaluate_line(const int* ids, Field u, int j, FaceValues& v)
{
    const int d = j / 18, b = j / 3 % 3, c = j % 3;
    const double x = edge(1 + j / 9 % 2);
    const Vec mid  = u[ids[index(3, d, 1, b, c)]];
    const Vec l = u[ids[index(3, d, 0, b, c)]] - mid, r = u[ids[index(3, d, 2, b, c)]] - mid;
    v.normal[j] = l * grad2(0, x) + r * grad2(2, x);
    v.value[j]  = mid + l * shape2(0, x) + r * shape2(2, x);
}

MARS_Q21_DEV void scatter_diffusion(int i, const Vec* flux, int id, int n, double* y)
{
    Vec r{};
    for (int d = 0; d < 3; ++d)
    {
        const int a = coord(i, d, 3), b = coord(i, (d + 1) % 3, 3), c = coord(i, (d + 2) % 3, 3);
        const int p = 18 * d + 3 * b + c;
        if (a < 2) r = r + flux[p + 9 * a];
        if (a > 0) r = r - flux[p + 9 * (a - 1)];
    }
    accumulate(y, n, id, r);
}
struct FixedDiffusion
{
    Buffer<> table;
    explicit FixedDiffusion(const Mesh& m)
        : table(18 * 54 * m.ne)
    {
    }
    void setup(Mesh m) { MARS_Q21_RUN(panel_weights, 54 * m.ne, m, table.p); }
};
} // namespace mars::fem::q21
