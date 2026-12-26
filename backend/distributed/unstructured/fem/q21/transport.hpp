#pragma once
#include <cmath>
#include <cstddef>
#ifdef __CUDACC__
#include <cuda_runtime.h>
#define MARS_Q21_HD __host__ __device__ inline
#else
#define MARS_Q21_HD inline
#endif

namespace mars::fem::q21
{
struct Vec
{
    double x, y, z;
    MARS_Q21_HD Vec operator+(Vec b) const { return {x + b.x, y + b.y, z + b.z}; }
    MARS_Q21_HD Vec operator-(Vec b) const { return {x - b.x, y - b.y, z - b.z}; }
    MARS_Q21_HD Vec operator*(double s) const { return {x * s, y * s, z * s}; }
};
MARS_Q21_HD double dot(Vec a, Vec b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
MARS_Q21_HD Vec cross(Vec a, Vec b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }

struct Field
{
    const double *x, *y, *z;
    MARS_Q21_HD Vec operator[](int i) const { return {x[i], y[i], z[i]}; }
};
struct Element
{
    Vec vertices[8], advector[27];
    double flux[240], net[64];
};

// Cyclic axes keep the panel normal pointing from low to high.
MARS_Q21_HD int index(int n, int d, int a, int b, int c)
{
    if (d == 0) return (a * n + b) * n + c;
    if (d == 1) return (c * n + a) * n + b;
    return (b * n + c) * n + a;
}
MARS_Q21_HD int panel(int d, int a, int b, int c) { return ((5 * d + a) * 4 + b) * 4 + c; }
MARS_Q21_HD double cut(int i)
{
    constexpr double t = 0.21132486540518711775;
    return i == 0 ? 0. : i == 1 ? t : i == 2 ? .5 : i == 3 ? 1. - t : 1.;
}
MARS_Q21_HD Vec interpolate(Vec a, Vec b, double t) { return a + (b - a) * t; }
MARS_Q21_HD Vec interpolate(Vec a, Vec b, Vec c, double t)
{
    return b + (a - b) * ((1. - t) * (1. - 2. * t)) + (c - b) * (t * (2. * t - 1.));
}
MARS_Q21_HD void gather(Element& e, int i, const int* ids, Field coords, Field u)
{
    e.advector[i] = u[ids[i]];
    if (i < 8) e.vertices[i] = coords[ids[18 * (i / 4) + 6 * (i / 2 % 2) + 2 * (i % 2)]];
}

MARS_Q21_HD void balance(Element& e, int i)
{
    const int x = i / 16, y = i / 4 % 4, z = i % 4;
    e.net[i] = e.flux[panel(0, x + 1, y, z)] - e.flux[panel(0, x, y, z)] + e.flux[panel(1, y + 1, z, x)] -
               e.flux[panel(1, y, z, x)] + e.flux[panel(2, z + 1, x, y)] - e.flux[panel(2, z, x, y)];
}

// In each 2x2x2 octant send its entire imbalance to the Q1 corner.
// The minimum-norm correction is the cube graph Laplacian inverse
// followed by an edge difference. Its three transverse weights are 7,2,1 / 24.
MARS_Q21_HD void reconstruct(Element& e, int i)
{
    const int d = i / 32, a = i / 16 % 2, b = i / 4 % 4, c = i % 4;
    double sum = 0., delta = 0.;
    for (int j = 0; j < 4; ++j)
    {
        const int y = b ^ (j / 2), z = c ^ (j % 2);
        const double lo = e.net[index(4, d, 2 * a, y, z)], hi = e.net[index(4, d, 2 * a + 1, y, z)];
        sum += lo + hi;
        delta += (j == 0 ? 7 : j == 3 ? 1 : 2) * (hi - lo);
    }
    const int dist = (b != 3 * (b / 2)) + (c != 3 * (c / 2));
    delta          = (delta + (1 - 2 * a) * (dist == 0 ? 7 : dist == 1 ? 2 : 1) * sum) / 24.;
    e.flux[panel(d, 2 * a + 1, b, c)] += delta;
}

MARS_Q21_HD void add(double* target, double v)
{
#ifdef __CUDA_ARCH__
    atomicAdd(target, v);
#else
    *target += v;
#endif
}

} // namespace mars::fem::q21
#undef MARS_Q21_HD
