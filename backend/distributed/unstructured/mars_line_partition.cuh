#pragma once
#include "cstone/sfc/box_mpi.hpp"

namespace mars::line_sfc
{
namespace
{
void check(cudaError_t code)
{
    if (code == cudaSuccess) return;
    std::fprintf(stderr, "Cornerstone line metric: %s\n", cudaGetErrorString(code));
    MPI_Abort(MPI_COMM_WORLD, 2);
}

struct Points { double *x, *y, *z; };
using Count = unsigned long long;

__global__ void centres(ConnPtrs<uint64_t, 8> conn, const double* x, const double* y, const double* z,
                        size_t n, Points reps, unsigned char* normal)
{
    size_t e = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (e >= n) return;
    double p[8][3], sum[3] = {};
    for (int c = 0; c < 8; ++c)
    {
        auto v = conn.ptrs[c][e];
        p[c][0] = x[v];
        p[c][1] = y[v];
        p[c][2] = z[v];
        for (int j = 0; j < 3; ++j) sum[j] += p[c][j];
    }
    reps.x[e] = 0.125 * sum[0];
    reps.y[e] = 0.125 * sum[1];
    reps.z[e] = 0.125 * sum[2];
    if (normal) normal[e] = direction(p);
}

__global__ void count_slabs(Points reps, const unsigned char* normal, size_t n, cstone::Box<double> box,
                            Count* hist)
{
    size_t e = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (e >= n) return;
    double pos[3] = {(reps.x[e] - box.xmin()) * (bins / box.lx()),
                     (reps.y[e] - box.ymin()) * (bins / box.ly()),
                     (reps.z[e] - box.zmin()) * (bins / box.lz())};
    for (int j = 0; j < 3; ++j)
    {
        int bin = j * bins + index(pos[j]);
        atomicAdd(hist + bin, 1ull);
        if (j == normal[e]) atomicAdd(hist + 3 * bins + bin, 1ull);
    }
}

// Build one map per axis, identical on all ranks. Combining the histograms before
// taking the prefix sums makes the result independent of the Exodus read slices.
__global__ void build_maps(const Count* hist, cstone::Box<double> box, bool line, double* table)
{
    int axis = blockIdx.x;
    const double lo[3] = {box.xmin(), box.ymin(), box.zmin()};
    const double len[3] = {box.lx(), box.ly(), box.lz()};
    const Count* counts = hist + axis * bins;
    double* a = table + stride * axis;
    __shared__ double scan[bins];
    int lane = threadIdx.x;
    for (int i = lane; i < bins; i += blockDim.x) scan[i] = double(counts[i]);
    __syncthreads();
    for (int s = bins / 2; s; s /= 2)
    {
        for (int i = lane; i < s; i += blockDim.x) scan[i] += scan[i + s];
        __syncthreads();
    }
    double mean = scan[0] / bins;
    __syncthreads();
    for (int i = lane; i < bins; i += blockDim.x)
        scan[i] = weight(counts[i], counts[3 * bins + i], mean, line);
    __syncthreads();
    if (lane == 0)
    {
        a[0] = lo[axis];
        a[1] = bins / len[axis];
        a[2] = 0;
        for (int i = 1; i < bins; ++i) scan[i] += scan[i - 1];
    }
    __syncthreads();
    // Temper the physical aspect ratio without stretching the box to a cube.
    double extent = map_extent(len[axis], box.maxExtent());
    for (int i = lane; i < bins; i += blockDim.x) a[i + 3] = extent * (scan[i] / scan[bins - 1]);
}

__global__ void remap(Points reps, size_t n, const double* table)
{
    size_t e = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (e >= n) return;
    reps.x[e] = project(table, 0, reps.x[e]);
    reps.y[e] = project(table, 1, reps.y[e]);
    reps.z[e] = project(table, 2, reps.z[e]);
}
} // namespace

void representatives(Mode mode, ConnPtrs<uint64_t, 8> conn, const double* x, const double* y, const double* z,
                     size_t n, double* rx, double* ry, double* rz, double* table)
{
    constexpr int block = 256;
    int grid = int((n + block - 1) / block);
    Points reps{rx, ry, rz};
    thrust::device_vector<unsigned char> axis(table ? n : 0);
    if (n) centres<<<grid, block>>>(conn, x, y, z, n, reps, table ? thrust::raw_pointer_cast(axis.data()) : nullptr);
    check(cudaGetLastError());
    if (!table) return;
    auto box = cstone::makeGlobalBox(cstone::execution::gpuDefaultStream, rx, ry, rz, n, MPI_COMM_WORLD);
    if (!(box.minExtent() > 0)) MPI_Abort(MPI_COMM_WORLD, 3);
    constexpr int count = 6 * bins;
    thrust::device_vector<Count> local(count, 0), global(count);
    auto send = thrust::raw_pointer_cast(local.data());
    auto recv = thrust::raw_pointer_cast(global.data());
    if (n) count_slabs<<<grid, block>>>(reps, thrust::raw_pointer_cast(axis.data()), n, box, send);
    check(cudaGetLastError());
    check(cudaStreamSynchronize(0));
    if (MPI_Allreduce(send, recv, count, MPI_UNSIGNED_LONG_LONG, MPI_SUM, MPI_COMM_WORLD) != MPI_SUCCESS)
        MPI_Abort(MPI_COMM_WORLD, 4);
    build_maps<<<3, block>>>(recv, box, mode == Mode::line, table);
    check(cudaGetLastError());
    if (n) remap<<<grid, block>>>(reps, n, table);
    check(cudaGetLastError());
    check(cudaStreamSynchronize(0));
}
} // namespace mars::line_sfc
