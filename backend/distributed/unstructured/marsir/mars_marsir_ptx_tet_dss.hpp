#pragma once

#include "mars_marsir_ptx_cellwise.hpp"
#include "backend/distributed/unstructured/solvers/mars_cellwise_tet_topology.hpp"

namespace mars::marsir
{

class TetDssPtx : private CellwisePtx
{
public:
    TetDssPtx(const std::string& path, int p)
        : CellwisePtx(path, p)
        , sum_(function("tet_dss_p" + std::to_string(p)))
        , residual_(function("tet_residual_dss_p" + std::to_string(p)))
    {
    }

    // ghost holds received values, or received differences when minus is supplied.
    // row numbers the copies of owned elements followed by their ghost elements.
    void run(const double* values,
             const double* ghost,
             double* out,
             long long local,
             const thrust::device_vector<int>& row,
             const cellwise::TetDssStars& stars,
             const cellwise::ElementList& set,
             const double* minus = nullptr,
             cudaStream_t stream = 0)
    {
        if (!set.count) return;
        const long long nodes = (p_ + 1) * (p_ + 2) * (p_ + 3) / 6;
        const long long size  = static_cast<long long>(row.size());
        if (local < 0 || local > size / nodes || set.count < 0 || set.count > local)
            throw std::invalid_argument("invalid tetrahedral DSS launch dimensions");
        const long long owned = local * nodes;
        std::vector<Arg> args{{values, owned}, {ghost, size - owned}};
        if (minus) args.push_back({minus, owned});
        args.push_back(element_list(set, set.ids ? local : set.count));
        args.push_back(vec(row));
        args.push_back(vec(stars.offsets));
        args.push_back(vec(stars.entries));
        args.push_back({out, owned});
        launch(minus ? residual_ : sum_, args, set.count, stream);
    }

private:
    CUfunction sum_, residual_;
};

} // namespace mars::marsir
