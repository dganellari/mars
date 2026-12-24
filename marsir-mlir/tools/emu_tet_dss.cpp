#include "emu_warp_runtime.h"
#include "tet_dss_fixture.hpp"
#include <cstdio>
#include <thread>

#define JOIN_(a, b) a##b
#define JOIN(a, b) JOIN_(a, b)
#define TET_DSS JOIN(tet_dss_p, MIR_DSS_P)
#define TET_RESIDUAL JOIN(tet_residual_dss_p, MIR_DSS_P)

using D = Desc<double>;
using I = Desc<int>;
extern "C" void JOIN(_mlir_ciface_, TET_DSS)(D*, D*, I*, I*, I*, I*, D*);
extern "C" void JOIN(_mlir_ciface_, TET_RESIDUAL)(D*, D*, D*, I*, I*, I*, I*, D*);
extern "C" int64_t JOIN(TET_DSS, __threads)();

template<typename T>
Desc<T> desc(std::vector<T>& v)
{
    return {v.data(), v.data(), 0, {static_cast<int64_t>(v.size())}, {1}};
}

namespace
{
using namespace tet_dss_test;
void apply(Buffer& values, Buffer& ghost, Buffer& minus, bool residual, Indices& work, Tables& t, Buffer& out)
{
    auto v = desc(values), g = desc(ghost), m = desc(minus), dest = desc(out);
    auto e = desc(work), row = desc(t.row), off = desc(t.offsets), ent = desc(t.entries);
    Warp block;
    block.bar.threads = static_cast<int>(JOIN(TET_DSS, __threads)());
    warp              = &block;
    // A single block exercises grid-stride execution and empty work lists.
    std::vector<std::thread> lanes;
    for (int i = 0; i < block.bar.threads; ++i)
        lanes.emplace_back(
            [&, i]
            {
                tlLane  = i;
                tlBlock = 0;
                tlGrid  = 1;
                if (residual)
                    JOIN(_mlir_ciface_, TET_RESIDUAL)(&v, &g, &m, &e, &row, &off, &ent, &dest);
                else
                    JOIN(_mlir_ciface_, TET_DSS)(&v, &g, &e, &row, &off, &ent, &dest);
            });
    for (auto& lane : lanes)
        lane.join();
}
} // namespace

int main(int argc, char** argv)
{
    int rank = 0, ranks = 1;
#ifdef MIR_TET_DSS_MPI
    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &ranks);
#endif
    try
    {
#ifdef MIR_TET_DSS_MPI
        tet_dss_test::run(MIR_DSS_P, rank, ranks, tet_dss_test::host_tables, apply);
#else
        for (int partitions : {1, 2})
            for (int r = 0; r < partitions; ++r)
                tet_dss_test::run(MIR_DSS_P, r, partitions, tet_dss_test::host_tables, apply);
#endif
    }
    catch (const std::exception& error)
    {
        std::fprintf(stderr, "rank %d: %s\n", rank, error.what());
#ifdef MIR_TET_DSS_MPI
        MPI_Abort(MPI_COMM_WORLD, 1);
#endif
        return 1;
    }
#ifdef MIR_TET_DSS_MPI
    MPI_Finalize();
#endif
    if (!rank)
        std::printf("TET DSS p=%d: six triangular face orientations, edge and vertex stars, residual and element "
                    "subsets: PASS\n",
                    MIR_DSS_P);
    return 0;
}
