// Steady incompressible Navier-Stokes on red-refined Hex8 or Tet4 meshes with hanging nodes
// (fem/mars_navier_stokes.hpp).
//
// The unit-cube flow u = curl(psi, 0, psi) / 4 with psi = sin^2(pi x) sin^2(pi y) sin^2(pi z), and
// p = cos(pi x) cos(pi y) cos(pi z) / 2, held steady by its body force. u is divergence free and zero on the whole
// boundary; p = 0 is fixed at the origin corner. BDF1 steps run until max(|u^{n+1} - u^n|, |phi|) < tol. At the
// steady state phi = 0, so the error is the spatial one of the stabilized scheme.
// docs/design/cvfem_hanging_ns_ref.py gives the expected values on tests/amr/data/cvfem_hanging; --no-interface
// leaves out the flux pieces of the split faces (hanging nodes still tied).
//
// Timing: --steps=N runs exactly N steps and prints the stage times of the last N - 5. --conforming (levels 0
// only) gives the solver no hanging nodes, so it takes the conforming path (on hexes PCG instead of GMRES).
//
//   srun -n 4 ./mars_amr_ns_hanging --mesh=cube8_d15.mesh --levels=1
//   srun -n 4 ./mars_amr_ns_hanging --element=tet --mesh=tet_cube8_d15.mesh --levels=1

#include "backend/distributed/unstructured/domain.hpp"
#include "backend/distributed/unstructured/amr/mars_amr.hpp"
#include "backend/distributed/unstructured/fem/mars_navier_stokes.hpp"
#include "backend/distributed/unstructured/utils/mars_gpu_reduce.hpp"

#include <thrust/execution_policy.h>
#include <thrust/functional.h>
#include <thrust/iterator/counting_iterator.h>

#include <cmath>
#include <cstdio>
#include <memory>
#include <mpi.h>
#include <string>

using namespace mars;
using namespace mars::fem;
using KeyType  = uint64_t;
using RealType = double;

constexpr double kVelocity = 0.25;
constexpr double kPressure = 0.5;

// Value, first and second derivative of one factor of psi or of its derivatives.
struct Factor
{
    double v, d, dd;
};

__host__ __device__ inline Factor sinSquared(double t) // sin^2(pi t)
{
    const double s = sin(M_PI * t);
    return {s * s, M_PI * sin(2 * M_PI * t), 2 * M_PI * M_PI * cos(2 * M_PI * t)};
}

__host__ __device__ inline Factor sinDouble(double t) // sin(2 pi t)
{
    return {sin(2 * M_PI * t), 2 * M_PI * cos(2 * M_PI * t), -4 * M_PI * M_PI * sin(2 * M_PI * t)};
}

// Adds coef f(x) g(y) h(z) to a component's value, gradient and Laplacian.
__host__ __device__ inline void addTerm(double coef, Factor f, Factor g, Factor h, double& v, double grad[3],
                                        double& lap)
{
    v += coef * f.v * g.v * h.v;
    grad[0] += coef * f.d * g.v * h.v;
    grad[1] += coef * f.v * g.d * h.v;
    grad[2] += coef * f.v * g.v * h.d;
    lap += coef * (f.dd * g.v * h.v + f.v * g.dd * h.v + f.v * g.v * h.dd);
}

// u = (psi_y, psi_z - psi_x, -psi_y) times kVelocity, its gradient (grad[i][k] = d u_i / d x_k) and Laplacian
__host__ __device__ inline void flow(double x, double y, double z, double u[3], double grad[3][3], double lap[3])
{
    const Factor sx = sinSquared(x), sy = sinSquared(y), sz = sinSquared(z);
    const Factor tx = sinDouble(x), ty = sinDouble(y), tz = sinDouble(z);
    const double c = kVelocity * M_PI;
    for (int i = 0; i < 3; ++i)
    {
        u[i] = lap[i] = 0;
        grad[i][0] = grad[i][1] = grad[i][2] = 0;
    }
    addTerm(c, sx, ty, sz, u[0], grad[0], lap[0]);
    addTerm(c, sx, sy, tz, u[1], grad[1], lap[1]);
    addTerm(-c, tx, sy, sz, u[1], grad[1], lap[1]);
    addTerm(-c, sx, ty, sz, u[2], grad[2], lap[2]);
}

__host__ __device__ inline double pressure(double x, double y, double z)
{
    return kPressure * cos(M_PI * x) * cos(M_PI * y) * cos(M_PI * z);
}

// f = (u . grad) u + grad p - nu lap u
__global__ void forceKernel(size_t n, const double* x, const double* y, const double* z, double nu, double* fx,
                            double* fy, double* fz)
{
    const size_t i = blockIdx.x * size_t(blockDim.x) + threadIdx.x;
    if (i >= n) return;
    double u[3], g[3][3], lap[3];
    flow(x[i], y[i], z[i], u, g, lap);
    const double sx = sin(M_PI * x[i]), sy = sin(M_PI * y[i]), sz = sin(M_PI * z[i]);
    const double cx = cos(M_PI * x[i]), cy = cos(M_PI * y[i]), cz = cos(M_PI * z[i]);
    const double gp[3] = {-M_PI * kPressure * sx * cy * cz, -M_PI * kPressure * cx * sy * cz,
                          -M_PI * kPressure * cx * cy * sz};
    double* f[3]       = {fx, fy, fz};
    for (int k = 0; k < 3; ++k)
        f[k][i] = u[0] * g[k][0] + u[1] * g[k][1] + u[2] * g[k][2] + gp[k] - nu * lap[k];
}

// Walls everywhere (u = 0, the exact value), p = 0 at the corner lo.
struct WallsAndCorner
{
    double lo[3], hi[3], eps;
    __device__ NodeCondition<double> operator()(double x, double y, double z) const
    {
        NodeCondition<double> c;
        const double v[3] = {x, y, z};
        bool wall = false, corner = true;
        for (int d = 0; d < 3; ++d)
        {
            wall   = wall || fabs(v[d] - lo[d]) < eps || fabs(v[d] - hi[d]) < eps;
            corner = corner && fabs(v[d] - lo[d]) < eps;
        }
        c.velocityFixed = wall;
        c.pressureFixed = corner;
        return c;
    }
};

template<int N>
struct Corners
{
    const KeyType* c[N];
};

// 1 for elements whose centroid lies in (lo, hi)^3
template<int N>
__global__ void boxKernel(Corners<N> conn, size_t numElements, const double* x, const double* y, const double* z,
                          double lo, double hi, double* indicator)
{
    const size_t e = blockIdx.x * size_t(blockDim.x) + threadIdx.x;
    if (e >= numElements) return;
    double m[3] = {0, 0, 0};
    for (int i = 0; i < N; ++i)
    {
        const KeyType s = conn.c[i][e];
        m[0] += x[s] / N;
        m[1] += y[s] / N;
        m[2] += z[s] / N;
    }
    bool in = true;
    for (int d = 0; d < 3; ++d)
        in = in && m[d] > lo && m[d] < hi;
    indicator[e] = in ? 1.0 : 0.0;
}

// The largest change of u, v, w, p at the DOF slots since the saved copies
struct Change
{
    const uint8_t* isDof;
    const double *u0, *u1, *u2, *p, *s0, *s1, *s2, *sp;
    __host__ __device__ double operator()(size_t i) const
    {
        if (!isDof[i]) return 0.0;
        return fmax(fmax(fabs(u0[i] - s0[i]), fabs(u1[i] - s1[i])), fmax(fabs(u2[i] - s2[i]), fabs(p[i] - sp[i])));
    }
};

// Nodal errors at the DOF slots: velocity (max over the components) or pressure (against p - p(lo))
struct NodalError
{
    const uint8_t* isDof;
    const double *x, *y, *z, *u0, *u1, *u2, *p;
    double pLo;
    bool velocity;
    __host__ __device__ double operator()(size_t i) const
    {
        if (!isDof[i]) return 0.0;
        if (!velocity) return fabs(p[i] - (pressure(x[i], y[i], z[i]) - pLo));
        double u[3], g[3][3], lap[3];
        flow(x[i], y[i], z[i], u, g, lap);
        return fmax(fabs(u0[i] - u[0]), fmax(fabs(u1[i] - u[1]), fabs(u2[i] - u[2])));
    }
};

struct Options
{
    std::string mesh;
    bool tet      = false;
    int levels    = 1;
    double lo     = 0.25, hi = 0.75;
    double nu     = 0.1;
    double dt     = 0.01;
    double tol    = 1e-10;
    double solverTol = 1e-12;
    int maxSteps  = 2000;
    int bucketSize = 64;
    bool interface = true;
    int fixedSteps  = 0; // > 0: timing run of exactly this many steps
    bool conforming = false;
};

constexpr int kWarmupSteps = 5;

double globalMax(double local)
{
    MPI_Allreduce(MPI_IN_PLACE, &local, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    return local;
}

template<class ElementTag>
int run(const Options& opt, int rank)
{
    constexpr int N = ElementTag::NodesPerElement;
    using Manager   = amr::AmrManager<ElementTag, KeyType, RealType>;
    using Domain    = typename Manager::Domain;
    using Solver    = NavierStokes<KeyType, RealType, ElementTag>;
    using Vector  = cstone::DeviceVector<double>;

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

    for (int level = 0; level < opt.levels; ++level)
    {
        Domain& domain = amr.domain();
        domain.cacheNodeCoordinates();
        const size_t numElements = domain.getElementCount();
        const auto& conn         = domain.getElementToNodeConnectivity();
        Corners<N> c;
        [&]<std::size_t... I>(std::index_sequence<I...>) { ((c.c[I] = std::get<I>(conn).data()), ...); }
        (std::make_index_sequence<N>{});
        Vector indicator(numElements > 0 ? numElements : 1, 0.0), field(domain.getNodeCount(), 0.0), next;
        if (numElements > 0)
            boxKernel<N><<<unsigned((numElements + 255) / 256), 256>>>(c, numElements, domain.getNodeX().data(),
                                                                    domain.getNodeY().data(), domain.getNodeZ().data(),
                                                                    opt.lo, opt.hi, indicator.data());
        cudaCheckError();
        amr.adaptMesh(indicator.data(), field.data(), next);
    }

    Domain& domain = amr.domain();
    domain.cacheNodeCoordinates();
    std::unique_ptr<HangingNodes<KeyType, RealType>> hanging;
    if (!opt.conforming) hanging = std::make_unique<HangingNodes<KeyType, RealType>>(domain);
    const Box<RealType> box = boundingBox(domain);
    const double eps        = 1e-8 * box.extent();
    WallsAndCorner rule{{box.lo[0], box.lo[1], box.lo[2]}, {box.hi[0], box.hi[1], box.hi[2]}, eps};

    typename Solver::Params prm;
    prm.nu         = opt.nu;
    prm.dt         = opt.dt;
    prm.bdf2       = false;
    prm.tolerance  = opt.solverTol;
    prm.splitFaces = opt.interface;
    Solver ns(domain, prm, rule, {}, nullptr, hanging.get());

    const size_t n = domain.getNodeCount();
    const double *x = domain.getNodeX().data(), *y = domain.getNodeY().data(), *z = domain.getNodeZ().data();
    {
        Vector f[3];
        for (auto& v : f)
            v.resize(n > 0 ? n : 1);
        if (n > 0)
            forceKernel<<<unsigned((n + 255) / 256), 256>>>(n, x, y, z, opt.nu, f[0].data(), f[1].data(), f[2].data());
        cudaCheckError();
        ns.setBodyForce(f[0], f[1], f[2]);
    }
    ns.start();

    Vector saved[4];
    for (auto& v : saved)
        v.resize(n > 0 ? n : 1);
    Vector* state[4] = {&ns.u, &ns.v, &ns.w, &ns.p};
    const uint8_t* isDof = ns.space().isDof();

    bool pass  = true;
    int steps  = 0;
    double last = 0;
    const int maxSteps = opt.fixedSteps > 0 ? opt.fixedSteps : opt.maxSteps;
    for (steps = 1; steps <= maxSteps; ++steps)
    {
        if (opt.fixedSteps > kWarmupSteps && steps == kWarmupSteps + 1) ns.resetTiming();
        for (int k = 0; k < 4; ++k)
            cudaMemcpyAsync(saved[k].data(), state[k]->data(), n * sizeof(double), cudaMemcpyDeviceToDevice);
        if (!ns.step())
        {
            pass = false;
            break;
        }
        // after the step: the corrector swaps the velocity buffers
        Change change{isDof,           ns.u.data(),     ns.v.data(),     ns.w.data(),    ns.p.data(),
                      saved[0].data(), saved[1].data(), saved[2].data(), saved[3].data()};
        last = globalMax(n ? mars::transformReduce(thrust::counting_iterator<size_t>(0),
                                                   thrust::counting_iterator<size_t>(n), change, 0.0,
                                                   thrust::maximum<double>())
                           : 0.0);
        if (rank == 0 && steps % 100 == 0)
        {
            std::printf("[amr-ns] step=%d change=%.3e pressure_it=%d velocity_it=%d\n", steps, last,
                        ns.pressureIterations(), ns.velocityIterations(0));
            std::fflush(stdout);
        }
        if (!std::isfinite(last))
        {
            pass = false;
            break;
        }
        if (opt.fixedSteps == 0 && last < opt.tol) break;
    }
    steps                = std::min(steps, maxSteps);
    const bool converged = pass && (opt.fixedSteps > 0 || last < opt.tol);
    if (opt.fixedSteps > kWarmupSteps) ns.printTiming(opt.fixedSteps - kWarmupSteps);

    const double pLo = pressure(box.lo[0], box.lo[1], box.lo[2]);
    NodalError err{isDof, x, y, z, ns.u.data(), ns.v.data(), ns.w.data(), ns.p.data(), pLo, true};
    auto first = thrust::counting_iterator<size_t>(0), end = thrust::counting_iterator<size_t>(n);
    const double uErr = globalMax(n ? mars::transformReduce(first, end, err, 0.0, thrust::maximum<double>()) : 0.0);
    err.velocity      = false;
    const double pErr = globalMax(n ? mars::transformReduce(first, end, err, 0.0, thrust::maximum<double>()) : 0.0);
    const double continuity = ns.maxContinuity();

    long long elements = (long long)domain.localElementCount(), splitFaces = ns.splitFaces();
    MPI_Allreduce(MPI_IN_PLACE, &elements, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, &splitFaces, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
    // Continuity holds to the solver tolerance on every control volume of the tied unknowns
    pass = converged && std::isfinite(uErr) && std::isfinite(pErr) && continuity < 1e-8;
    if (rank == 0)
    {
        std::printf("[amr-ns] levels=%d elements=%lld dofs=%lld hanging=%lld split_faces=%lld interface=%d "
                    "steps=%d change=%.3e u_err=%.9e p_err=%.9e continuity=%.3e\n",
                    opt.levels, elements, ns.globalDofs(), hanging ? hanging->globalCount() : 0LL, splitFaces,
                    int(opt.interface),
                    steps, last, uErr, pErr, continuity);
        std::printf("[amr-ns] %s\n", pass ? "PASS" : "FAIL");
    }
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
        else if (a == "--element=hex") opt.tet = false;
        else if (a == "--element=tet") opt.tet = true;
        else if (a.rfind("--levels=", 0) == 0) opt.levels = std::stoi(value("--levels="));
        else if (a.rfind("--box=", 0) == 0)
        {
            const std::string v = value("--box=");
            const size_t comma  = v.find(',');
            bad                 = bad || comma == std::string::npos;
            if (!bad) opt.lo = std::stod(v.substr(0, comma)), opt.hi = std::stod(v.substr(comma + 1));
        }
        else if (a.rfind("--nu=", 0) == 0) opt.nu = std::stod(value("--nu="));
        else if (a.rfind("--dt=", 0) == 0) opt.dt = std::stod(value("--dt="));
        else if (a.rfind("--tol=", 0) == 0) opt.tol = std::stod(value("--tol="));
        else if (a.rfind("--solver-tol=", 0) == 0) opt.solverTol = std::stod(value("--solver-tol="));
        else if (a.rfind("--max-steps=", 0) == 0) opt.maxSteps = std::stoi(value("--max-steps="));
        else if (a.rfind("--bucket-size=", 0) == 0) opt.bucketSize = std::stoi(value("--bucket-size="));
        else if (a == "--no-interface") opt.interface = false;
        else if (a.rfind("--steps=", 0) == 0) opt.fixedSteps = std::stoi(value("--steps="));
        else if (a == "--conforming") opt.conforming = true;
        else bad = true;
    }
    if (bad || opt.mesh.empty() || opt.levels < 0 || !(opt.nu > 0) || !(opt.dt > 0) || !(opt.tol > 0) ||
        !(opt.solverTol > 0) || opt.maxSteps <= 0 || !(opt.lo < opt.hi) || opt.fixedSteps < 0 ||
        (opt.conforming && opt.levels != 0))
    {
        if (rank == 0)
            std::fprintf(stderr, "usage: %s --mesh=FILE [--element=hex|tet] [--levels=N] [--box=lo,hi] [--nu=V] "
                                 "[--dt=T] [--tol=T] [--steps=N] [--conforming] "
                                 "[--solver-tol=T] [--max-steps=N] [--bucket-size=N] [--no-interface]\n",
                         argv[0]);
        MPI_Finalize();
        return 2;
    }
    if (rank == 0)
        std::printf("[amr-ns] mesh=%s element=%s levels=%d box=(%g,%g) nu=%g dt=%g interface=%d\n", opt.mesh.c_str(),
                    opt.tet ? "tet" : "hex", opt.levels, opt.lo, opt.hi, opt.nu, opt.dt, int(opt.interface));
    const int status = opt.tet ? run<TetTag>(opt, rank) : run<HexTag>(opt, rank);
    MPI_Finalize();
    return status;
}
