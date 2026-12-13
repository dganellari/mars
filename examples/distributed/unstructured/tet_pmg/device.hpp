#pragma once
#include "mesh.hpp"
#include <mpi.h>
#ifdef __CUDACC__
#include "backend/distributed/unstructured/fem/mars_ho_dof_handler_tet_gpu.hpp"
#include "backend/distributed/unstructured/marsir/mars_marsir_ptx_tet_dss.hpp"
#include "backend/distributed/unstructured/solvers/mars_cellwise_fcg.hpp"
#include <thrust/for_each.h>
#include <thrust/iterator/counting_iterator.h>
#define TET_FOR [=] __device__
#else
#define TET_FOR [=]
#endif

namespace tet_solve
{
#ifdef __CUDACC__
template<class T>
using Array = thrust::device_vector<T>;
template<class T>
T* ptr(Array<T>& a)
{
    return thrust::raw_pointer_cast(a.data());
}
template<class T>
const T* ptr(const Array<T>& a)
{
    return thrust::raw_pointer_cast(a.data());
}
template<class F>
void each(int n, F f)
{
    auto i = thrust::make_counting_iterator(0);
    thrust::for_each(thrust::device, i, i + n, f);
}
inline void ready() { MARS_CELLWISE_CK(cudaStreamSynchronize(0)); }
template<class T>
std::vector<T> download(const Array<T>& a)
{
    std::vector<T> h(a.size());
    thrust::copy(a.begin(), a.end(), h.begin());
    return h;
}
#else
template<class T>
using Array = std::vector<T>;
template<class T>
T* ptr(Array<T>& a)
{
    return a.data();
}
template<class T>
const T* ptr(const Array<T>& a)
{
    return a.data();
}
template<class F>
void each(int n, F f)
{
    for (int i = 0; i < n; ++i)
        f(i);
}
inline void ready() {}
template<class T>
std::vector<T> download(const Array<T>& a)
{
    return a;
}
#endif

#ifndef __CUDACC__
template<class T>
struct Memref1D
{
    const T *allocated, *aligned;
    int64_t offset = 0, size, stride = 1;
    Memref1D(const T* p, int64_t n)
        : allocated(p)
        , aligned(p)
        , size(n)
    {
    }
};
using RealRef  = Memref1D<double>;
using IndexRef = Memref1D<int>;
using HostDss  = void(RealRef*, RealRef*, IndexRef*, IndexRef*, IndexRef*, IndexRef*, RealRef*);
extern "C" HostDss _mlir_ciface_tet_dss_p3, _mlir_ciface_tet_dss_p1;
#endif
class Gather
{
    const Mesh& m;
    int nodes;
    Array<double> ghosts;
#ifdef __CUDACC__
    mars::marsir::TetDssPtx kernel;
    Array<int> row;
    mars::cellwise::TetDssStars stars;
#else
    Indices row, offsets, entries, elements;
#endif
public:
    Gather(const Mesh& mesh, int p, const std::string& dir)
        : m(mesh)
        , nodes(p == 3 ? 20 : 4)
        , ghosts((m.ids.size() - m.owned) * nodes)
#ifdef __CUDACC__
        , kernel(dir + "/tet_dss_p" + std::to_string(p) + "_sm90.ptx", p)
#endif
    {
#ifdef __CUDACC__
        mars::fem::HoTetDofHandler handler;
        mars::fem::HoTetOwnershipDeviceData device;
        mars::fem::buildDofsFromHost(handler, m.corners, m.xyz, p == 3 ? m.nodes : m.linear, &device);
        row.swap(device.elemDof);
        stars = mars::cellwise::buildTetDssStars(row, Array<long long>(m.ids), nodes, device.numDof);
#else
        const auto& h = p == 3 ? m.fine : m.coarse;
        row           = h.elemDof;
        offsets.assign(h.numDof + 1, 0);
        entries.resize(row.size());
        elements.resize(m.owned);
        std::iota(elements.begin(), elements.end(), 0);
        std::iota(entries.begin(), entries.end(), 0);
        std::sort(entries.begin(), entries.end(), [&](int a, int b)
                  { return std::tie(row[a], m.ids[a / nodes]) < std::tie(row[b], m.ids[b / nodes]); });
        for (int r : row)
            ++offsets[r + 1];
        std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
#endif
    }
    void sum(const double* in, double* out)
    {
        MPI_Request req[4];
        int count = 0;
        if (!ghosts.empty())
        {
            ready();
            for (int side = 0; side < 2; ++side)
                if (m.neighbours[side] >= 0)
                {
                    MPI_Irecv(ptr(ghosts) + (m.receive_start[side] - m.owned) * nodes, m.slab * nodes, MPI_DOUBLE,
                              m.neighbours[side], nodes, MPI_COMM_WORLD, &req[count++]);
                    MPI_Isend(in + m.send_start[side] * nodes, m.slab * nodes, MPI_DOUBLE, m.neighbours[side], nodes,
                              MPI_COMM_WORLD, &req[count++]);
                }
            MPI_Waitall(count, req, MPI_STATUSES_IGNORE);
        }
#ifdef __CUDACC__
        kernel.run(in, ptr(ghosts), out, m.owned, row, stars, {nullptr, m.owned});
#else
        RealRef input(in, m.owned * nodes), ghost(ptr(ghosts), ghosts.size()), output(out, m.owned * nodes);
        IndexRef list(ptr(elements), elements.size()), rows(ptr(row), row.size()), off(ptr(offsets), offsets.size()),
            ent(ptr(entries), entries.size());
        auto sum = nodes == 20 ? _mlir_ciface_tet_dss_p3 : _mlir_ciface_tet_dss_p1;
        sum(&input, &ghost, &list, &rows, &off, &ent, &output);
#endif
    }
};
} // namespace tet_solve
