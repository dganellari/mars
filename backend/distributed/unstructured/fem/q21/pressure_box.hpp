#pragma once
#include "mesh.hpp"

namespace mars::fem::q21
{
// Optional auxiliary grid for a fixed, axis-aligned box with prescribed velocity.
// The physical mesh inside the box can be deformed.
struct PressureBox
{
    Vec lower, upper;
    int cells;
};

struct BoxPoint
{
    Vec fraction;
    int base;
};

MARS_Q21_DEV int box_coordinate(double x, double lower, double upper, int cells, double& fraction)
{
    const double t = fmax(0., fmin(double(cells), cells * ((x - lower) / (upper - lower))));
    const int left = t < cells ? int(t) : cells - 1;
    fraction       = t - left;
    return left;
}

MARS_Q21_KERNEL void box_points(Mesh m, PressureBox box, const double* diagonal, BoxPoint* points)
{
    MARS_Q21_LOOP(i, m.m)
    {
        if (!diagonal[i]) continue;
        const Vec a = m.x[i];
        const int b = box.cells;
        Vec f;
        const int x = box_coordinate(a.x, box.lower.x, box.upper.x, b, f.x);
        const int y = box_coordinate(a.y, box.lower.y, box.upper.y, b, f.y);
        const int z = box_coordinate(a.z, box.lower.z, box.upper.z, b, f.z);
        points[i]   = {f, (x * (b + 1) + y) * (b + 1) + z};
    }
}

MARS_Q21_DEV int box_entry(BoxPoint point, int n, int j, double& weight)
{
    const int x = j / 4, y = j / 2 % 2, z = j % 2;
    const Vec f = point.fraction;
    weight      = shape1(x, f.x) * shape1(y, f.y) * shape1(z, f.z);
    return point.base + (x * n + y) * n + z;
}

MARS_Q21_KERNEL void box_restrict(int count,
                                  Ownership own,
                                  int n,
                                  const BoxPoint* points,
                                  const double* diagonal,
                                  const double* local,
                                  const double* r,
                                  double* rhs,
                                  double* coarse, double weight)
{
    MARS_Q21_LOOP(i, count)
    {
        if (!diagonal[i]) continue;
        rhs[i] = (local[i] / diagonal[i]) * r[i];
        // The residual is already integrated. Each shared row enters P^T exactly once.
        if (!own.owns(i)) continue;
        const double scaled = -weight * r[i];
        for (int j = 0; j < 8; ++j)
        {
            double w;
            const int id = box_entry(points[i], n, j, w);
            add(coarse + id, w * scaled);
        }
    }
}

MARS_Q21_KERNEL void box_combine(int count,
                                 int n,
                                 const BoxPoint* points,
                                 const double* diagonal,
                                 const double* local,
                                 const double* coarse,
                                 double* z)
{
    MARS_Q21_LOOP(i, count)
    {
        if (!diagonal[i]) continue;
        double value = z[i];
        for (int j = 0; j < 8; ++j)
        {
            double w;
            const int id = box_entry(points[i], n, j, w);
            value += w * coarse[id];
        }
        // Diagonal shares sum to one, including on edges and corners.
        z[i] = (local[i] / diagonal[i]) * value;
    }
}

MARS_Q21_KERNEL void box_modes(int n, Vec size, double* basis, double* inverse)
{
    MARS_Q21_LOOP(i, n * n * n)
    {
        constexpr double pi = 3.14159265358979323846;
        const int b         = n - 1;
        if (i < n * n)
        {
            const int k = i / n;
            // Cosines are orthonormal with half mass at the two endpoints.
            basis[i] = sqrt((k == 0 || k == b ? 1. : 2.) / b) * cos(pi * k * (i % n) / b);
        }
        double symbol         = 0.;
        const double length[] = {size.x, size.y, size.z};
        for (int d = 0; d < 3; ++d)
        {
            const double s = sin(.5 * pi * coord(i, d, n) / b);
            symbol += 4. * s * s * length[(d + 1) % 3] * length[(d + 2) % 3] / (b * length[d]);
        }
        inverse[i] = i == 0 ? 0. : 1. / symbol;
    }
}

// Solve the lumped Neumann problem on the small grid only. The impulse
// gauge and the true D M_free^-1 G residual are still handled by GMRES.
template<bool transpose>
MARS_Q21_KERNEL void
box_transform(int n, int stride, const double* basis, const double* inverse, const double* x, double* y)
{
    MARS_Q21_LOOP(i, n * n * n)
    {
        const int row = i / stride % n, base = i - row * stride;
        double sum = 0.;
        for (int j = 0; j < n; ++j)
            sum += basis[transpose ? j * n + row : row * n + j] * x[base + j * stride];
        y[i] = inverse ? sum * inverse[i] : sum;
    }
}

struct BoxCorrection
{
    int n;
    Buffer<BoxPoint> points;
    Buffer<> local, rhs, basis, inverse, grid, tmp;
    BoxCorrection(PressureBox box, Mesh m, const double* diagonal)
        : n(box.cells + 1)
        , points(m.m)
        , local(m.m)
        , rhs(m.m)
        , basis(n * n)
        , inverse(n * n * n)
        , grid(inverse.n)
        , tmp(inverse.n)
    {
        MARS_Q21_RUN(box_points, m.m, m, box, diagonal, points.p);
        MARS_Q21_RUN(box_modes, grid.n, n, box.upper - box.lower, basis.p, inverse.p);
    }
    void solve()
    {
        MARS_Q21_RUN(box_transform<false>, grid.n, n, 1, basis.p, nullptr, grid.p, tmp.p);
        MARS_Q21_RUN(box_transform<false>, grid.n, n, n, basis.p, nullptr, tmp.p, grid.p);
        MARS_Q21_RUN(box_transform<false>, grid.n, n, n * n, basis.p, inverse.p, grid.p, tmp.p);
        MARS_Q21_RUN(box_transform<true>, grid.n, n, n * n, basis.p, nullptr, tmp.p, grid.p);
        MARS_Q21_RUN(box_transform<true>, grid.n, n, n, basis.p, nullptr, grid.p, tmp.p);
        MARS_Q21_RUN(box_transform<true>, grid.n, n, 1, basis.p, nullptr, tmp.p, grid.p);
    }
};
} // namespace mars::fem::q21
