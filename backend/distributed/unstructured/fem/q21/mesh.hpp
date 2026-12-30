#pragma once
#include "planes.hpp"
#include <cstdio>
#include <stdexcept>
#include <vector>
#include <algorithm>
#include <cmath>
#include <numeric>
#ifdef __CUDACC__
#include <thrust/execution_policy.h>
#include <thrust/sequence.h>
#include <thrust/partition.h>
#endif

namespace mars::fem::q21
{

inline void require(bool b, const char* why)
{
    if (!b) throw std::runtime_error(why);
}

#ifdef __CUDACC__
inline void check(cudaError_t code) { require(code == cudaSuccess, cudaGetErrorString(code)); }
#define MARS_Q21_DEV __device__ inline
#define MARS_Q21_KERNEL static __global__
#define MARS_Q21_LOOP(i, n) for (int i = blockDim.x * blockIdx.x + threadIdx.x; i < (n); i += (n))
#define MARS_Q21_RUN(f, n, ...)                                                                                        \
    do                                                                                                                 \
    {                                                                                                                  \
        f<<<((n) + 127) / 128, 128>>>(__VA_ARGS__);                                                                    \
        check(cudaGetLastError());                                                                                     \
    } while (false)
#else
#define MARS_Q21_DEV inline
#define MARS_Q21_KERNEL inline
#define MARS_Q21_LOOP(i, n) for (int i = 0; i < (n); i++)
#define MARS_Q21_RUN(f, n, ...) f(__VA_ARGS__)
#endif

template<class T = double>
struct Buffer
{
    T* p;
    int n;
    explicit Buffer(int m)
        : n(m)
    {
#ifdef __CUDACC__
        check(cudaMalloc(reinterpret_cast<void**>(&p), sizeof(T) * n));
#else
        p = new T[n];
#endif
    }
    Buffer(const Buffer&)            = delete;
    Buffer& operator=(const Buffer&) = delete;
    void put(const T* a)
    {
#ifdef __CUDACC__
        check(cudaMemcpy(p, a, n * sizeof(T), cudaMemcpyHostToDevice));
#else
        std::copy_n(a, n, p);
#endif
    }
    std::vector<T> read() const
    {
        std::vector<T> a(n);
#ifdef __CUDACC__
        check(cudaMemcpy(a.data(), p, n * sizeof(T), cudaMemcpyDeviceToHost));
#else
        std::copy_n(p, n, a.data());
#endif
        return a;
    }
    ~Buffer()
    {
#ifdef __CUDACC__
        if (cudaFree(p) != cudaSuccess) std::terminate();
#else
        delete[] p;
#endif
    }
};
struct Mesh
{
    int ne, n, m;
    const int *v, *p, *wall;
    Field x;
    double *mass, *weight;
};
inline Field field(const double* a, int n) { return {a, a + n, a + 2 * n}; }
inline void zero(double* p, int n)
{
#ifdef __CUDACC__
    check(cudaMemset(p, 0, n * sizeof(double)));
#else
    std::fill_n(p, n, 0.);
#endif
}
MARS_Q21_DEV double shape1(int i, double a) { return i ? a : 1. - a; }
MARS_Q21_DEV double shape2(int i, double a)
{
    return i == 0 ? (1 - a) * (1 - 2 * a) : i == 1 ? 4 * a * (1 - a) : a * (2 * a - 1);
}
MARS_Q21_DEV double grad2(int i, double a) { return i == 0 ? 4 * a - 3 : i == 1 ? 4 - 8 * a : 4 * a - 1; }
MARS_Q21_DEV double edge(int i) { return cut(i + (i >= 2)); }
MARS_Q21_DEV int coord(int i, int d, int n) { return (d == 0 ? i / (n * n) : d == 1 ? i / n : i) % n; }
MARS_Q21_DEV int corner(int i) { return 18 * (i / 4) + 6 * (i / 2 % 2) + 2 * (i % 2); }
MARS_Q21_DEV void accumulate(double* y, int n, int id, Vec a)
{
    add(y + id, a.x);
    add(y + n + id, a.y);
    add(y + 2 * n + id, a.z);
}
struct Metric
{
    Vec area[3];
    double det;
};
// Each cofactor column is oriented towards increasing reference coordinate.
MARS_Q21_DEV Metric metric(const Mesh& m, int e, const double* t)
{
    Vec J[3]{};
    const int* ids = m.v + e * 27;
    for (int d = 0; d < 3; d++)
        for (int j = 0; j < 4; j++)
        {
            const double w = shape1(j / 2, t[(d + 1) % 3]) * shape1(j % 2, t[(d + 2) % 3]);
            Vec a          = m.x[ids[corner(index(2, d, 0, j / 2, j % 2))]];
            Vec b          = m.x[ids[corner(index(2, d, 1, j / 2, j % 2))]];
            J[d]           = J[d] + (b - a) * w;
        }
    Metric g;
    for (int d = 0; d < 3; d++)
        g.area[d] = cross(J[(d + 1) % 3], J[(d + 2) % 3]);
    g.det = dot(J[0], g.area[0]);
    return g;
}

// The Q1 basis times det J and the cofactor-weighted Q1 gradient
// have degree at most three in each direction on a trilinear hex.
MARS_Q21_KERNEL void build_mass(Mesh m)
{
    MARS_Q21_LOOP(k, m.ne * 27)
    {
        const int e = k / 27, i = k % 27, id = m.v[k];

        double vol = 0., wq = 0.;
        for (int l = 0; l < 8; ++l)
        {
            double t[3], a[3], w = .125;
            for (int d = 0; d < 3; d++)
            {
                const int r       = coord(i, d, 3);
                a[d]              = cut(1 + 2 * coord(l, d, 2));
                const double span = edge(r + 1) - edge(r);
                t[d]              = edge(r) + span * a[d];
                w *= span;
            }
            Metric g = metric(m, e, t);
            vol += g.det * w;
            if (i < 8)
            {
                double s = .125;
                for (int d = 0; d < 3; d++)
                    s *= shape1(coord(i, d, 2), a[d]);
                wq += s * metric(m, e, a).det;
            }
        }
        add(m.mass + id, vol);
        if (i < 8) add(m.weight + m.p[e * 8 + i], wq);
    }
}

// Q1 corners occupy the first m entries of the Q2 numbering. Shared values
// are replicated after assembly, but contribute only once to global sums.
struct Ownership
{
    const int* owner;
    int rank;
    int stride;
    MARS_Q21_DEV bool owns(int i) const { return owner[i % stride] == rank; }
};
struct SharedNodes
{
    int count = 0;
    const int* ids = nullptr;
};
MARS_Q21_KERNEL void mark_shared_nodes(SharedNodes shared, int* mask)
{
    MARS_Q21_LOOP(i, shared.count)
    {
#ifdef __CUDACC__
        atomicExch(mask + shared.ids[i], 1);
#else
        mask[shared.ids[i]] = 1;
#endif
    }
}
template<int width>
struct TouchesSharedNode
{
    const int* ids;
    const int* mask;
#ifdef __CUDACC__
    __host__ __device__
#endif
        bool
        operator()(int e) const
    {
        for (int i = 0; i < width; i++)
            if (mask[ids[width * e + i]]) return true;
        return false;
    }
};
template<int width>
inline int order_elements(int ne, int n, const int* ids, SharedNodes nodes, int* order)
{
    Buffer<int> mask(n);
#ifdef __CUDACC__
    check(cudaMemset(mask.p, 0, n * sizeof(int)));
#else
    std::fill_n(mask.p, n, 0);
#endif
    MARS_Q21_RUN(mark_shared_nodes, nodes.count, nodes, mask.p);
    TouchesSharedNode<width> boundary{ids, mask.p};
#ifdef __CUDACC__
    thrust::sequence(thrust::device, order, order + ne);
    auto mid = thrust::stable_partition(thrust::device, order, order + ne, boundary);
    check(cudaGetLastError());
#else
    std::iota(order, order + ne, 0);
    auto mid = std::stable_partition(order, order + ne, boundary);
#endif
    return int(mid - order);
}
struct Exchange
{
    Ownership owned;
    explicit Exchange(Ownership o)
        : owned(o)
    {
    }
    virtual ~Exchange()                                                   = default;
    // Field values are copied from their owner. Element contributions are summed.
    virtual void synchronize(double* velocity, double* pressure) const = 0;
    virtual void assemble(double* x, int components, bool pressure) const = 0;
    // A nonempty list permits computing interior elements during the exchange.
    virtual SharedNodes velocity_boundary() const { return {}; }
    virtual void start_velocity(double* x) const { assemble(x, 3, false); }
    virtual void finish_velocity(double*) const {}
    virtual SharedNodes pressure_boundary() const { return {}; }
    virtual void start_pressure(double* x) const { assemble(x, 1, true); }
    virtual void finish_pressure(double*) const {}
    virtual void reduce(double* values, int count) const = 0;
    // The box solver can lend the exchange its transform workspace.
    virtual void sum_grid(double* values, double*, int count) const { reduce(values, count); }
};
} // namespace mars::fem::q21
