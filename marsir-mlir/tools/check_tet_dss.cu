// Native counterpart of the warp-emulator gate. The numbering, star tables
// and summation are built or run on each rank's GPU. The fixture exchanges
// copies in host buffers so transport does not require CUDA-aware MPI.
#define MIR_TET_DSS_MPI
#include "tet_dss_fixture.hpp"
#include "backend/distributed/unstructured/fem/mars_ho_dof_handler_tet_gpu.hpp"
#include "backend/distributed/unstructured/marsir/mars_marsir_ptx_tet_dss.hpp"
#include <cstdio>

namespace
{
using namespace tet_dss_test;
template<class T>
auto ptr(thrust::device_vector<T>& v)
{
    return thrust::raw_pointer_cast(v.data());
}

struct DeviceTables
{
    thrust::device_vector<int> row;
    mars::cellwise::TetDssStars stars;
};

DeviceTables
build(const mars::fem::HoTetDofHandler&, const std::vector<int64_t>& ids, const Indices& corners, const Mesh& mesh)
{
    mars::fem::HoTetDofHandler handler;
    mars::fem::HoTetOwnershipDeviceData device;
    mars::fem::buildDofsFromHost(handler, corners, mesh.xyz, mesh.nodes, &device);
    auto stars = mars::cellwise::buildTetDssStars(device.elemDof, thrust::device_vector<int64_t>(ids), mesh.nodes.Np,
                                                  device.numDof);
    return {std::move(device.elemDof), std::move(stars)};
}

void cuda_check(cudaError_t err)
{
    if (err != cudaSuccess) throw std::runtime_error(cudaGetErrorString(err));
}
} // namespace

int main(int argc, char** argv)
{
    MPI_Init(&argc, &argv);
    int rank, ranks;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &ranks);
    try
    {
        if (argc != 3) throw std::invalid_argument("usage: check_tet_dss degree kernel.ptx");
        MPI_Comm local_comm;
        MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, rank, MPI_INFO_NULL, &local_comm);
        int local_rank, local_size, devices;
        MPI_Comm_rank(local_comm, &local_rank);
        MPI_Comm_size(local_comm, &local_size);
        cuda_check(cudaGetDeviceCount(&devices));
        if (!devices) throw std::runtime_error("no visible GPU");
        int gpu = local_rank % devices;
        cuda_check(cudaSetDevice(gpu));
        cudaDeviceProp prop{};
        cuda_check(cudaGetDeviceProperties(&prop, gpu));
        std::vector<cudaUUID_t> uuids(local_size);
        MPI_Allgather(&prop.uuid, sizeof(cudaUUID_t), MPI_BYTE, uuids.data(), sizeof(cudaUUID_t), MPI_BYTE, local_comm);
        for (int i = 0; i < local_rank; ++i)
            if (!std::memcmp(&uuids[i], &prop.uuid, sizeof(cudaUUID_t)))
                throw std::runtime_error("two local test ranks selected the same GPU");
        MPI_Comm_free(&local_comm);
        cuda_check(cudaFree(nullptr));
        const int p = std::stoi(argv[1]), np = (p + 1) * (p + 2) * (p + 3) / 6;
        mars::marsir::TetDssPtx kernel(argv[2], p);
        auto apply = [&](Buffer& v, Buffer& g, Buffer& m, bool residual, Indices& work, DeviceTables& t, Buffer& out)
        {
            thrust::device_vector<double> values(v), ghost(g), minus(m), result(out);
            thrust::device_vector<int> elements(work);
            kernel.run(ptr(values), ptr(ghost), ptr(result), v.size() / np, t.row, t.stars,
                       {ptr(elements), static_cast<long long>(work.size())}, residual ? ptr(minus) : nullptr);
            cuda_check(cudaDeviceSynchronize());
            thrust::copy(result.begin(), result.end(), out.begin());
        };
        tet_dss_test::run(p, rank, ranks, build, apply);
    }
    catch (const std::exception& error)
    {
        std::fprintf(stderr, "rank %d: %s\n", rank, error.what());
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    MPI_Finalize();
    if (!rank) std::printf("PASS native tet DSS p=%s ranks=%d\n", argv[1], ranks);
}
