// CVFEM diffusion -lap u = f on red-refined Hex8 meshes with hanging nodes.
//
// The hanging nodes are tied to the corners of the coarse edge or face they lie on (HangingNodes, DofSpace:
// P^T K P), and each coarse face that meets four finer hexes gets the flux on the pieces where a coarse control
// volume touches a fine one (fem/mars_cvfem_hanging_element.hpp). The CVFEM matrix is not symmetric on distorted
// hexes, so GMRES with BoomerAMG solves it.
//
//   --problem=linear  u = 1 + 2x + 3y - z, f = 0: the discrete solution is exact at every node, hanging ones
//                     included. Without the face pieces (--no-interface) it is not on a distorted mesh.
//   --problem=sine    u = sin(pi x) sin(pi y) sin(pi z), f = 3 pi^2 u: the nodal error.
// Each level refines the elements whose centroid lies in (lo, hi)^3 (--box=lo,hi, default 0.25,0.75).
// --check-scs compares the 12 sub-control-surface fluxes with the production CVFEM kernel's
// (mars_cvfem_hex_kernel.hpp) on every own element. docs/design/cvfem_hanging_ref.py gives the expected values
// for the meshes in tests/amr/data/cvfem_hanging.
//
//   srun -n 4 ./mars_amr_cvfem_hanging --mesh=cube8_d15.mesh --problem=linear --levels=1

#include "backend/distributed/unstructured/domain.hpp"
#include "backend/distributed/unstructured/amr/mars_amr.hpp"
#include "backend/distributed/unstructured/fem/mars_dof_space.hpp"
#include "backend/distributed/unstructured/fem/mars_cvfem_hanging.hpp"
#include "backend/distributed/unstructured/fem/mars_cvfem_hex_kernel.hpp"
#include "backend/distributed/unstructured/solvers/mars_hypre_amg_pcg_solver.hpp"
#include "backend/distributed/unstructured/utils/mars_gpu_reduce.hpp"

#include <thrust/binary_search.h>
#include <thrust/device_vector.h>
#include <thrust/execution_policy.h>
#include <thrust/functional.h>
#include <thrust/iterator/counting_iterator.h>
#include <thrust/iterator/transform_iterator.h>
#include <thrust/scan.h>
#include <thrust/sort.h>
#include <thrust/unique.h>

#include <cmath>
#include <cstdio>
#include <memory>
#include <mpi.h>
#include <string>

using namespace mars;
using namespace mars::fem;
using KeyType  = uint64_t;
using RealType = double;

struct Problem
{
    bool linear = true;
    __host__ __device__ double u(double x, double y, double z) const
    {
        return linear ? 1 + 2 * x + 3 * y - z : sin(M_PI * x) * sin(M_PI * y) * sin(M_PI * z);
    }
    __host__ __device__ double f(double x, double y, double z) const
    {
        return linear ? 0.0 : 3 * M_PI * M_PI * u(x, y, z);
    }
};

struct Options
{
    std::string mesh;
    Problem problem;
    int levels      = 1;
    double lo = 0.25, hi = 0.75;
    double tol      = 1e-12;
    int maxIter     = 500;
    int bucketSize  = 64;
    bool interface  = true;
    bool checkScs   = false;
};

// Every corner pair of the own elements as (row << 32 | col), then the diagonal of every slot.
__global__ void patternKernel(HexCorners<KeyType> conn, size_t first, size_t own, size_t numSlots,
                              unsigned long long* keys)
{
    const size_t t = blockIdx.x * size_t(blockDim.x) + threadIdx.x;
    if (t < own)
    {
        const size_t e = first + t;
        for (int i = 0; i < 8; ++i)
            for (int j = 0; j < 8; ++j)
                keys[(t * 8 + i) * 8 + j] = (unsigned long long)conn.c[i][e] << 32 | (unsigned long long)conn.c[j][e];
    }
    else if (t < own + numSlots)
    {
        const unsigned long long s = t - own;
        keys[own * 64 + s]         = s << 32 | s;
    }
}

struct PatternCol
{
    __host__ __device__ int operator()(unsigned long long k) const { return int(k & 0xffffffffULL); }
};
struct PatternRow
{
    __host__ __device__ unsigned long long operator()(long long r) const { return (unsigned long long)r << 32; }
};

__device__ inline void cornersOf(const HexCorners<KeyType>& conn, size_t e, const double* x, const double* y,
                                 const double* z, int (&n)[8], double (&X)[8][3])
{
    for (int i = 0; i < 8; ++i)
    {
        n[i]    = int(conn.c[i][e]);
        X[i][0] = x[n[i]];
        X[i][1] = y[n[i]];
        X[i][2] = z[n[i]];
    }
}

// Element flux operator and load f(x_i) V_i of the own elements, added into the slot CSR and load vector
__global__ void assembleKernel(HexCorners<KeyType> conn, size_t first, size_t own, const double* x, const double* y,
                               const double* z, const uint8_t* splitFaces, Problem p, const int* rowPtr,
                               const int* cols, double* values, double* load)
{
    const size_t t = blockIdx.x * size_t(blockDim.x) + threadIdx.x;
    if (t >= own) return;
    const size_t e = first + t;
    int n[8];
    double X[8][3], K[8][8], V[8];
    cornersOf(conn, e, x, y, z, n, X);
    cvfem_hex::diffusion(X, splitFaces ? splitFaces[e] : 0u, K, V);
    for (int i = 0; i < 8; ++i)
    {
        atomicAdd(&load[n[i]], p.f(X[i][0], X[i][1], X[i][2]) * V[i]);
        for (int j = 0; j < 8; ++j)
        {
            int lo = rowPtr[n[i]], hi = rowPtr[n[i] + 1];
            while (lo < hi) // sorted columns
            {
                const int mid = (lo + hi) / 2;
                if (cols[mid] < n[j]) lo = mid + 1;
                else hi = mid;
            }
            atomicAdd(&values[lo], K[i][j]);
        }
    }
}

// The 12 sub-control-surface fluxes of the production kernel against cvfem_hex::diffusion without split faces:
// the largest difference of each own element relative to its largest entry.
__global__ void checkScsKernel(HexCorners<KeyType> conn, size_t first, size_t own, const double* x, const double* y,
                               const double* z, double* rel)
{
    const size_t t = blockIdx.x * size_t(blockDim.x) + threadIdx.x;
    if (t >= own) return;
    int n[8];
    double X[8][3], K[8][8], V[8], P[8][8] = {};
    cornersOf(conn, first + t, x, y, z, n, X);
    cvfem_hex::diffusion(X, 0u, K, V);
    for (int ip = 0; ip < 12; ++ip)
    {
        const int L = hexLRSCV[2 * ip], R = hexLRSCV[2 * ip + 1];
        double A[3], dndx[8][3];
        computeAreaVector(ip, X, A);
        computeShapeDerivatives(ip, X, dndx);
        for (int c = 0; c < 8; ++c)
        {
            const double coef = -(dndx[c][0] * A[0] + dndx[c][1] * A[1] + dndx[c][2] * A[2]);
            P[L][c] += coef;
            P[R][c] -= coef;
        }
    }
    double diff = 0, scale = 0;
    for (int i = 0; i < 8; ++i)
        for (int j = 0; j < 8; ++j)
        {
            diff  = fmax(diff, fabs(K[i][j] - P[i][j]));
            scale = fmax(scale, fabs(P[i][j]));
        }
    rel[t] = diff / scale;
}

// 1 for elements whose centroid lies in (lo, hi)^3
__global__ void boxKernel(HexCorners<KeyType> conn, size_t numElements, const double* x, const double* y,
                          const double* z, double lo, double hi, double* indicator)
{
    const size_t e = blockIdx.x * size_t(blockDim.x) + threadIdx.x;
    if (e >= numElements) return;
    double m[3] = {0, 0, 0};
    for (int i = 0; i < 8; ++i)
    {
        const KeyType s = conn.c[i][e];
        m[0] += x[s] / 8;
        m[1] += y[s] / 8;
        m[2] += z[s] / 8;
    }
    bool in = true;
    for (int d = 0; d < 3; ++d)
        in = in && m[d] > lo && m[d] < hi;
    indicator[e] = in ? 1.0 : 0.0;
}

struct OnBox
{
    const double *x, *y, *z;
    const uint8_t* isDof;
    double lo[3], hi[3], eps;
    __host__ __device__ double operator()(size_t s) const
    {
        if (!isDof[s]) return 0;
        const double v[3] = {x[s], y[s], z[s]};
        bool on           = false;
        for (int d = 0; d < 3; ++d)
            on |= fabs(v[d] - lo[d]) < eps || fabs(v[d] - hi[d]) < eps;
        return on ? 1.0 : 0.0;
    }
};

struct NodalError
{
    const double *x, *y, *z, *uh;
    const uint8_t* synced;
    Problem p;
    __host__ __device__ double operator()(size_t s) const
    {
        return synced[s] ? fabs(uh[s] - p.u(x[s], y[s], z[s])) : 0.0;
    }
};

int run(const Options& opt, int rank)
{
    using Manager    = amr::AmrManager<HexTag, KeyType, RealType>;
    using Domain     = typename Manager::Domain;
    using Space      = DofSpace<KeyType, RealType, Domain>;
    using Vector     = cstone::DeviceVector<double>;
    const Problem& p = opt.problem;

    typename Manager::Config config;
    config.strategy       = amr::MarkingStrategy::Doerfler;
    config.refineFraction = 0.5;
    config.maxLevels      = 64;
    config.maxAdaptations = opt.levels;
    config.bucketSize     = opt.bucketSize;
    Manager amr(config);
    int numRanks = 1;
    MPI_Comm_size(MPI_COMM_WORLD, &numRanks);
    amr.initialize(opt.mesh, rank, numRanks);

    bool pass = true;
    Vector u;
    for (int level = 0; level <= opt.levels; ++level)
    {
        Domain& domain = amr.domain();
        domain.cacheNodeCoordinates();
        const size_t n = domain.getNodeCount(), numElements = domain.getElementCount();
        const size_t first = domain.startIndex(), own = domain.localElementCount();
        const double *x = domain.getNodeX().data(), *y = domain.getNodeY().data(), *z = domain.getNodeZ().data();
        const auto& conn = domain.getElementToNodeConnectivity();
        HexCorners<KeyType> c;
        [&]<std::size_t... I>(std::index_sequence<I...>) { ((c.c[I] = std::get<I>(conn).data()), ...); }
        (std::make_index_sequence<8>{});

        if (opt.checkScs && own > 0)
        {
            Vector rel(own);
            checkScsKernel<<<unsigned((own + 255) / 256), 256>>>(c, first, own, x, y, z, rel.data());
            cudaCheckError();
            double worst = mars::reduce(thrust::device_pointer_cast(rel.data()),
                                        thrust::device_pointer_cast(rel.data()) + own, 0.0, thrust::maximum<double>());
            MPI_Allreduce(MPI_IN_PLACE, &worst, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
            if (rank == 0) std::printf("[cvfem-scs-check] level=%d max_rel_diff=%.3e\n", level, worst);
            if (!(worst < 1e-12)) pass = false;
        }

        auto hanging = std::make_unique<HangingNodes<KeyType, RealType>>(domain);
        thrust::device_vector<uint8_t> splitFaces = splitFaceMask(domain);
        long long numSplit = numElements ? mars::transformReduce(splitFaces.begin(), splitFaces.end(), PopCount{}, 0LL,
                                                                 thrust::plus<long long>())
                                         : 0;
        MPI_Allreduce(MPI_IN_PLACE, &numSplit, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
        Space space(domain, nullptr, hanging.get());
        const uint8_t* isDof = space.isDof();

        // DOF numbering: owned DOFs of rank r follow those of ranks < r
        thrust::device_vector<int> dofIndex(n);
        thrust::transform(thrust::device, isDof, isDof + n, dofIndex.begin(), thrust::identity<int>());
        thrust::exclusive_scan(thrust::device, dofIndex.begin(), dofIndex.end(), dofIndex.begin(), 0);
        const long long numOwned = mars::count(isDof, isDof + n, uint8_t(1));
        long long dofStart       = 0;
        MPI_Exscan(&numOwned, &dofStart, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
        if (rank == 0) dofStart = 0;
        const int* idx = thrust::raw_pointer_cast(dofIndex.data());

        Vector gid(n);
        thrust::transform(thrust::device, thrust::counting_iterator<size_t>(0), thrust::counting_iterator<size_t>(n),
                          gid.data(), [=] __host__ __device__(size_t s) {
                              return isDof[s] ? double(dofStart + idx[s]) : -1.0;
                          });
        space.prolong(gid);
        thrust::device_vector<long long> slotGid(n);
        thrust::device_vector<int> dofRow(n);
        const double* g = gid.data();
        thrust::transform(thrust::device, thrust::counting_iterator<size_t>(0), thrust::counting_iterator<size_t>(n),
                          slotGid.begin(), [=] __host__ __device__(size_t s) { return llround(g[s]); });
        thrust::transform(thrust::device, thrust::counting_iterator<size_t>(0), thrust::counting_iterator<size_t>(n),
                          dofRow.begin(), [=] __host__ __device__(size_t s) { return isDof[s] ? idx[s] : -1; });

        // Slot CSR over the own elements. The split-face pieces stay inside the coarse element's rows and columns.
        const size_t numKeys = own * 64 + n;
        thrust::device_vector<unsigned long long> keys(numKeys);
        patternKernel<<<unsigned((own + n + 255) / 256), 256>>>(c, first, own, n, thrust::raw_pointer_cast(keys.data()));
        cudaCheckError();
        thrust::sort(thrust::device, keys.begin(), keys.end());
        const size_t nnz = thrust::unique(thrust::device, keys.begin(), keys.end()) - keys.begin();
        thrust::device_vector<int> rowPtr(n + 1), cols(nnz);
        thrust::transform(thrust::device, keys.begin(), keys.begin() + nnz, cols.begin(), PatternCol{});
        auto rowKeys = thrust::make_transform_iterator(thrust::counting_iterator<long long>(0), PatternRow{});
        thrust::lower_bound(thrust::device, keys.begin(), keys.begin() + nnz, rowKeys, rowKeys + n + 1, rowPtr.begin());
        thrust::device_vector<double> values(nnz, 0.0);
        Vector load(n, 0.0);
        const uint8_t* split = opt.interface ? thrust::raw_pointer_cast(splitFaces.data()) : nullptr;
        if (own > 0)
            assembleKernel<<<unsigned((own + 255) / 256), 256>>>(c, first, own, x, y, z, split, p,
                                                                  thrust::raw_pointer_cast(rowPtr.data()),
                                                                  thrust::raw_pointer_cast(cols.data()),
                                                                  thrust::raw_pointer_cast(values.data()), load.data());
        cudaCheckError();

        // Dirichlet values on the faces of the bounding box
        double lo[3], hi[3];
        const double* xyz[3] = {x, y, z};
        for (int d = 0; d < 3; ++d)
        {
            auto b = thrust::device_pointer_cast(xyz[d]);
            lo[d]  = n ? mars::reduce(b, b + n, 1e30, thrust::minimum<double>()) : 1e30;
            hi[d]  = n ? mars::reduce(b, b + n, -1e30, thrust::maximum<double>()) : -1e30;
        }
        MPI_Allreduce(MPI_IN_PLACE, lo, 3, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
        MPI_Allreduce(MPI_IN_PLACE, hi, 3, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
        Vector removed(n, 0.0), uD(n);
        OnBox onBox{x, y, z, isDof, {lo[0], lo[1], lo[2]}, {hi[0], hi[1], hi[2]}, 1e-8};
        thrust::transform(thrust::device, thrust::counting_iterator<size_t>(0), thrust::counting_iterator<size_t>(n),
                          removed.data(), onBox);
        const double* rm = removed.data();
        thrust::transform(thrust::device, thrust::counting_iterator<size_t>(0), thrust::counting_iterator<size_t>(n),
                          uD.data(), [=] __host__ __device__(size_t s) { return rm[s] != 0 ? p.u(x[s], y[s], z[s]) : 0.0; });
        space.prolong(uD);

        // b = P^T (F - K P u_D) on the free DOFs, 0 on the Dirichlet ones
        Vector residual(n);
        {
            const int* rp    = thrust::raw_pointer_cast(rowPtr.data());
            const int* cc    = thrust::raw_pointer_cast(cols.data());
            const double* vv = thrust::raw_pointer_cast(values.data());
            const double *f = load.data(), *ud = uD.data();
            thrust::transform(thrust::device, thrust::counting_iterator<size_t>(0), thrust::counting_iterator<size_t>(n),
                              residual.data(), [=] __host__ __device__(size_t s) {
                                  double r = f[s];
                                  for (int j = rp[s]; j < rp[s + 1]; ++j)
                                      r -= vv[j] * ud[cc[j]];
                                  return r;
                              });
        }
        space.restrict(residual);
        thrust::device_vector<double> rhs(numOwned), solution(numOwned, 0.0);
        {
            const double* r = residual.data();
            double* b       = thrust::raw_pointer_cast(rhs.data());
            thrust::for_each(thrust::device, thrust::counting_iterator<size_t>(0), thrust::counting_iterator<size_t>(n),
                             [=] __host__ __device__(size_t s) {
                                 if (isDof[s]) b[idx[s]] = rm[s] != 0 ? 0.0 : r[s];
                             });
        }

        thrust::device_vector<int> rows;
        thrust::device_vector<long long> colGids;
        thrust::device_vector<double> entries;
        space.restrictMatrix(thrust::raw_pointer_cast(rowPtr.data()), thrust::raw_pointer_cast(cols.data()),
                             thrust::raw_pointer_cast(values.data()), thrust::raw_pointer_cast(slotGid.data()),
                             thrust::raw_pointer_cast(dofRow.data()), rows, colGids, entries, removed.data());
        HypreMatrix A = hypreFromEntries(MPI_COMM_WORLD, dofStart, HYPRE_Int(numOwned), space.numDofs(), rows, colGids,
                                         entries);
        HypreAmgPcgSolver solver("MARS_CVFEM_AMG", 25, true);
        solver.setup(MPI_COMM_WORLD, std::move(A), opt.tol, opt.maxIter);
        const int iterations =
            solver.solve(thrust::raw_pointer_cast(rhs.data()), thrust::raw_pointer_cast(solution.data()));

        u.resize(n);
        {
            const double* sol = thrust::raw_pointer_cast(solution.data());
            const double* ud  = uD.data();
            thrust::transform(thrust::device, thrust::counting_iterator<size_t>(0), thrust::counting_iterator<size_t>(n),
                              u.data(), [=] __host__ __device__(size_t s) { return isDof[s] ? ud[s] + sol[idx[s]] : 0.0; });
        }
        space.prolong(u);
        double maxErr = n ? mars::transformReduce(thrust::counting_iterator<size_t>(0), thrust::counting_iterator<size_t>(n),
                                                  NodalError{x, y, z, u.data(), space.isSynced(), p}, 0.0,
                                                  thrust::maximum<double>())
                          : 0.0;
        long long elements = (long long)own;
        MPI_Allreduce(MPI_IN_PLACE, &maxErr, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
        MPI_Allreduce(MPI_IN_PLACE, &elements, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
        if (iterations < 0 || !std::isfinite(maxErr) || solver.lastRelativeResidual() > 1.01 * opt.tol) pass = false;
        if (rank == 0)
        {
            std::printf("[amr-cvfem] level=%d elements=%lld dofs=%lld hanging=%lld split_faces=%lld interface=%d "
                        "iterations=%d relres=%.3e max=%.6e\n",
                        level, elements, space.numDofs(), hanging->globalCount(), numSplit,
                        int(opt.interface), iterations, solver.lastRelativeResidual(), maxErr);
            std::fflush(stdout);
        }

        if (level == opt.levels) break;
        Vector indicator(numElements > 0 ? numElements : 1, 0.0);
        if (numElements > 0)
            boxKernel<<<unsigned((numElements + 255) / 256), 256>>>(c, numElements, x, y, z, opt.lo, opt.hi,
                                                                    indicator.data());
        cudaCheckError();
        Vector next;
        amr.adaptMesh(indicator.data(), u.data(), next);
        u = std::move(next);
    }
    if (rank == 0) std::printf("[amr-cvfem] %s\n", pass ? "PASS" : "FAIL");
    return pass ? 0 : 1;
}

int main(int argc, char** argv)
{
    MPI_Init(&argc, &argv);
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    int deviceCount = 0;
    cudaGetDeviceCount(&deviceCount);
    if (deviceCount > 0) cudaSetDevice(rank % deviceCount);

    Options opt;
    bool bad = false;
    for (int i = 1; i < argc; ++i)
    {
        const std::string a = argv[i];
        auto value          = [&](const char* key) { return a.substr(std::string(key).size()); };
        if (a.rfind("--mesh=", 0) == 0) opt.mesh = value("--mesh=");
        else if (a == "--problem=linear") opt.problem.linear = true;
        else if (a == "--problem=sine") opt.problem.linear = false;
        else if (a.rfind("--levels=", 0) == 0) opt.levels = std::stoi(value("--levels="));
        else if (a.rfind("--box=", 0) == 0)
        {
            const std::string v = value("--box=");
            const size_t comma  = v.find(',');
            bad                 = bad || comma == std::string::npos;
            if (!bad) opt.lo = std::stod(v.substr(0, comma)), opt.hi = std::stod(v.substr(comma + 1));
        }
        else if (a.rfind("--tol=", 0) == 0) opt.tol = std::stod(value("--tol="));
        else if (a.rfind("--max-iter=", 0) == 0) opt.maxIter = std::stoi(value("--max-iter="));
        else if (a.rfind("--bucket-size=", 0) == 0) opt.bucketSize = std::stoi(value("--bucket-size="));
        else if (a == "--no-interface") opt.interface = false;
        else if (a == "--check-scs") opt.checkScs = true;
        else bad = true;
    }
    if (bad || opt.mesh.empty() || opt.levels < 0 || !(opt.tol > 0) || opt.maxIter <= 0 || !(opt.lo < opt.hi))
    {
        if (rank == 0)
            std::fprintf(stderr, "usage: %s --mesh=FILE [--problem=linear|sine] [--levels=N] [--box=lo,hi] [--tol=T] "
                                 "[--max-iter=N] [--bucket-size=N] [--no-interface] [--check-scs]\n",
                         argv[0]);
        MPI_Finalize();
        return 2;
    }
    if (rank == 0)
        std::printf("[amr-cvfem] mesh=%s problem=%s levels=%d box=(%g,%g) interface=%d\n", opt.mesh.c_str(),
                    opt.problem.linear ? "linear" : "sine", opt.levels, opt.lo, opt.hi, int(opt.interface));
    const int status = run(opt, rank);
    MPI_Finalize();
    return status;
}
