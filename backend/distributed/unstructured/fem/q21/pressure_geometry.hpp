#pragma once
#include "mesh.hpp"

namespace mars::fem::q21
{
// Integrate the seven nonconstant Q1 differences over each velocity
// control volume. Subtracting corner zero keeps constant pressure exact.
MARS_Q21_KERNEL void gradient_weights(Mesh m, double* data)
{
    const int stride = 27 * m.ne;
    MARS_Q21_LOOP(k, stride)
    {
        const int e = k / 27, i = k % 27;
        Vec f[7] = {};
#ifdef __CUDA_ARCH__
#pragma unroll 1
#endif
        for (int l = 0; l < 8; ++l)
        {
            double t[3], w = .125;
            for (int d = 0; d < 3; ++d)
            {
                const int r       = coord(i, d, 3);
                const double span = edge(r + 1) - edge(r);
                t[d]              = edge(r) + span * cut(1 + 2 * coord(l, d, 2));
                w *= span;
            }
            const auto g = metric(m, e, t);
#ifdef __CUDA_ARCH__
#pragma unroll
#endif
            for (int j = 1; j < 8; ++j)
            {
                for (int d = 0; d < 3; ++d)
                {
                    const int b = (d + 1) % 3, c = (d + 2) % 3;
                    const double v = shape1(coord(j, b, 2), t[b]) * shape1(coord(j, c, 2), t[c]);
                    f[j - 1]       = f[j - 1] + g.area[d] * (w * v * (coord(j, d, 2) ? 1. : -1.));
                }
            }
        }
        for (int j = 0; j < 7; ++j)
        {
            data[k + (3 * j) * stride]     = f[j].x;
            data[k + (3 * j + 1) * stride] = f[j].y;
            data[k + (3 * j + 2) * stride] = f[j].z;
        }
    }
}
MARS_Q21_KERNEL void stored_gradient(Mesh m, const double* pressure, const double* data, double* out)
{
    const int stride = 27 * m.ne;
    MARS_Q21_LOOP(k, stride)
    {
        const int id = m.v[k];
        if (m.wall[id]) continue;
        const int* q = m.p + 8 * (k / 27);
        Vec v{};
        const double a = pressure[q[0]];
#ifdef __CUDA_ARCH__
#pragma unroll
#endif
        for (int j = 0; j < 7; ++j)
        {
            const Vec f{data[k + 3 * j * stride], data[k + (3 * j + 1) * stride], data[k + (3 * j + 2) * stride]};
            v = v + f * (pressure[q[j + 1]] - a);
        }
        accumulate(out, m.n, id, v);
    }
}
// The oriented area of a bilinear section is affine in the two
// transverse coordinates. Keep its three vector coefficients per plane.
MARS_Q21_KERNEL void sections(Mesh m, planes::Section* out)
{
    MARS_Q21_LOOP(k, 9 * m.ne)
    {
        const int d = k / 3 % 3, a = k % 3;
        const int* ids = m.v + (k / 9) * 27;
        const Vec x    = m.x[ids[index(3, d, a, 0, 0)]];
        const Vec b    = m.x[ids[index(3, d, a, 2, 0)]] - x;
        const Vec c    = m.x[ids[index(3, d, a, 0, 2)]] - x;
        const Vec bc   = m.x[ids[index(3, d, a, 2, 2)]] - x - b - c;
        out[k]         = {cross(b, c), cross(b, bc), cross(bc, c)};
    }
}
// On [0,1/2], integrate L_i and x L_i exactly. Reflection supplies
// the right half. The old two-point rule integrates the same cubics.
MARS_Q21_DEV double moment(int half, int i, bool linear)
{
    const int j    = half ? 2 - i : i;
    const double m = (j == 0 ? 5. : j == 1 ? 8. : -1.) / 24.;
    const double x = (j == 0 ? 3. : j == 1 ? 10. : -1.) / 96.;
    return linear ? (half ? m - x : x) : m;
}
MARS_Q21_KERNEL void stored_divergence(Mesh m, Field u, const planes::Section* table, double* out)
{
    MARS_Q21_LOOP(k, 36 * m.ne)
    {
        const int e = k / 36, d = k / 12 % 3, a = k / 4 % 3, b = k / 2 % 2, c = k % 2;
        const int* ids     = m.v + 27 * e;
        const auto section = table[k / 4];
        double flux        = 0.;
#ifdef __CUDA_ARCH__
#pragma unroll
#endif
        for (int j = 0; j < 9; ++j)
        {
            const double b0 = moment(b, j / 3, false), b1 = moment(b, j / 3, true);
            const double c0 = moment(c, j % 3, false), c1 = moment(c, j % 3, true);
            const Vec w = section.normal * (b0 * c0) + section.db * (b1 * c0) + section.dc * (b0 * c1);
            flux += dot(w, u[ids[index(3, d, a, j / 3, j % 3)]]);
        }
        const int* q = m.p + 8 * e;
        if (a > 0) add(out + q[index(2, d, a - 1, b, c)], flux);
        if (a < 2) add(out + q[index(2, d, a, b, c)], -flux);
    }
}
struct PressureGeometry
{
    Buffer<> grad;
    Buffer<planes::Section> div;
    explicit PressureGeometry(Mesh m)
        : grad(21 * 27 * m.ne)
        , div(9 * m.ne)
    {
    }
    void setup(Mesh m)
    {
        MARS_Q21_RUN(gradient_weights, 27 * m.ne, m, grad.p);
        MARS_Q21_RUN(sections, 9 * m.ne, m, div.p);
    }
};
} // namespace mars::fem::q21
