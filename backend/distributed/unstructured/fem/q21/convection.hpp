#pragma once
#include "fixed_diffusion.hpp"
namespace mars::fem::q21
{
// The Oseen advector stays fixed from the boundary lift through the last
// GMRES residual. Store its panel weights, never the transported vector.
struct Moments
{
    double mass, area, adv[9], mean[9];
};
struct TransportSetup
{
    Element e;
    planes::Planes t;
    double weights[9][96];
};
MARS_Q21_DEV Moments integrate_weights(TransportSetup& work, int face)
{
    const int d = face / 32, p = 2 * (face / 16 % 2) + 1, j = face / 4 % 4, k = face % 4;
    const double db = cut(j + 1) - cut(j), dc = cut(k + 1) - cut(k);
    const auto section = planes::section(work.e, d, p);
    Moments z{};
#ifdef __CUDA_ARCH__
#pragma unroll 1
#endif
    for (int q = 0; q < 16; ++q)
    {
        const double b = cut(j) + db * planes::abscissa(q / 4);
        const double c = cut(k) + dc * planes::abscissa(q % 4);
        const Vec u    = planes::sample(work.t.u + 9 * (face / 16), b).at(c);
        const Vec da   = section.at(b, c) * (db * dc * planes::weight(q / 4) * planes::weight(q % 4));
        const double m = dot(u, da), w = ::sqrt(dot(da, da));
        z.mass += m;
        z.area += w;
#ifdef __CUDA_ARCH__
#pragma unroll
#endif
        for (int i = 0; i < 9; ++i)
        {
            const double shape = shape2(i / 3, b) * shape2(i % 3, c);
            z.adv[i] += m * shape;
            z.mean[i] += w * shape;
        }
    }
    work.e.flux[panel(d, p, j, k)] = z.mass;
    return z;
}
MARS_Q21_DEV void correct_weights(TransportSetup& work, int face, const Moments& z)
{
    const int d = face / 32, p = 2 * (face / 16 % 2) + 1, j = face / 4 % 4, k = face % 4;
    // Use the original octant correction. Its input is the uncorrected
    // mass imbalance. The transported field is supplied later.
    reconstruct(work.e, face);
    const double mass  = work.e.flux[panel(d, p, j, k)];
    const double delta = mass - z.mass;
    for (int i = 0; i < 9; ++i)
        work.weights[i][face] = i == 4 ? mass : z.adv[i] + delta * (z.mean[i] / z.area);
}
// Merge the middle two transverse pieces. They touch the same Q2 row.
// Slot four stores the total corrected mass for a constant field.
MARS_Q21_DEV void
merge_weights(const TransportSetup& work, int j, int k, int stride, double* cache, const double* diffusion, double nu)
{
    const int b = j / 3 % 3, c = j % 3;
    const int y = b == 2 ? 3 : b, z = c == 2 ? 3 : c;
    const int face = 16 * (j / 9) + 4 * y + z;
    for (int i = 0; i < 9; ++i)
    {
        const double* w = work.weights[i] + face;
        double a        = w[0];
        if (c == 1) a += w[1];
        if (b == 1) a += w[4];
        if (b == 1 && c == 1) a += w[5];
        if (i != 4) a -= nu * diffusion[(9 + i) * stride + k];
        cache[i * stride + k] = a;
    }
}
MARS_Q21_KERNEL void build_transport(Mesh m, Field u, double* cache, const double* diffusion, double nu)
{
#ifdef __CUDACC__
    __shared__ TransportSetup work;
    const int j = threadIdx.x, e = blockIdx.x;
    const int* ids = m.v + 27 * e;
    if (j < 27) gather(work.e, j, ids, m.x, u);
    __syncthreads();
    if (j < 54) planes::project(work.e, work.t, j);
    for (int i = j; i < 144; i += 128)
        planes::outer_mass(work.e, i);
    __syncthreads();
    Moments z{};
    if (j < 96) z = integrate_weights(work, j);
    __syncthreads();
    if (j < 64) balance(work.e, j);
    __syncthreads();
    if (j < 96) correct_weights(work, j, z);
    __syncthreads();
    if (j < 54) merge_weights(work, j, e * 54 + j, 54 * m.ne, cache, diffusion, nu);
#else
    for (int e = 0; e < m.ne; ++e)
    {
        TransportSetup work;
        Moments z[96];
        for (int i = 0; i < 27; ++i)
            gather(work.e, i, m.v + 27 * e, m.x, u);
        for (int i = 0; i < 54; ++i)
            planes::project(work.e, work.t, i);
        for (int i = 0; i < 144; ++i)
            planes::outer_mass(work.e, i);
        for (int i = 0; i < 96; ++i)
            z[i] = integrate_weights(work, i);
        for (int i = 0; i < 64; ++i)
            balance(work.e, i);
        for (int i = 0; i < 96; ++i)
            correct_weights(work, i, z[i]);
        for (int j = 0; j < 54; ++j)
            merge_weights(work, j, e * 54 + j, 54 * m.ne, cache, diffusion, nu);
    }
#endif
}
MARS_Q21_DEV Vec
transport_panel(int j, int k, int stride, const double* cache, const double* diffusion, const FaceValues& v, double nu)
{
    const int offset = 9 * (j / 9);
    const Vec mid    = v.value[offset + 4];
    Vec f            = mid * cache[4 * stride + k];
#ifdef __CUDA_ARCH__
#pragma unroll
#endif
    for (int i = 0; i < 9; ++i)
    {
        if (i != 4) f = f + (v.value[offset + i] - mid) * cache[i * stride + k];
        f = f - v.normal[offset + i] * (nu * diffusion[i * stride + k]);
    }
    return f;
}
MARS_Q21_KERNEL void
cached_transport(Mesh m, Field v, const double* cache, const double* diffusion, double nu, double* y,
                 const int* order, int count)
{
#ifdef __CUDACC__
    __shared__ FaceValues values[2];
    __shared__ Vec flux[2][54];
    const int group = threadIdx.x / 64, j = threadIdx.x % 64;
    const int row = 2 * blockIdx.x + group;
    const int e = row < count ? (order ? order[row] : row) : 0;
    const int* ids = m.v + 27 * e;
    if (row < count && j < 54) evaluate_line(ids, v, j, values[group]);
    __syncthreads();
    if (row < count && j < 54)
        flux[group][j] = transport_panel(j, 54 * e + j, 54 * m.ne, cache, diffusion, values[group], nu);
    __syncthreads();
    if (row < count && j < 27) scatter_diffusion(j, flux[group], ids[j], m.n, y);
#else
    for (int row = 0; row < count; ++row)
    {
        const int e = order ? order[row] : row;
        FaceValues values;
        Vec flux[54];
        const int* ids = m.v + 27 * e;
        for (int j = 0; j < 54; ++j)
            evaluate_line(ids, v, j, values);
        for (int j = 0; j < 54; ++j)
            flux[j] = transport_panel(j, 54 * e + j, 54 * m.ne, cache, diffusion, values, nu);
        for (int j = 0; j < 27; ++j)
            scatter_diffusion(j, flux, ids[j], m.n, y);
    }
#endif
}
struct ConvectionCache
{
    Buffer<> cache;
    explicit ConvectionCache(const Mesh& m)
        : cache(9 * 54 * m.ne)
    {
    }
    void setup(Mesh m, const double* u, const FixedDiffusion& fixed, double nu)
    {
        MARS_Q21_RUN(build_transport, 128 * m.ne, m, field(u, m.n), cache.p, fixed.table.p, nu);
    }
    void accumulate(Mesh m, const double* x, double* y, const FixedDiffusion& fixed, double nu,
                    const int* order, int count) const
    {
        if (count)
            MARS_Q21_RUN(cached_transport, 64 * count, m, field(x, m.n), cache.p, fixed.table.p, nu, y, order, count);
    }
    void apply(Mesh m, const double* x, double* y, const FixedDiffusion& fixed, double nu) const
    {
        zero(y, 3 * m.n);
        accumulate(m, x, y, fixed, nu, nullptr, m.ne);
    }
};
} // namespace mars::fem::q21
