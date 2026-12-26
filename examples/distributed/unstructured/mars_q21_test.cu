#ifdef __CUDACC__
#include "mars.hpp"
#include "backend/distributed/unstructured/domain.hpp"
#include "backend/distributed/unstructured/utils/mars_generate_cube.hpp"
#endif
#include "backend/distributed/unstructured/fem/mars_q21_space.hpp"
#include <fstream>
#include <climits>
#include <cstdlib>

namespace mars::fem::q21::test
{
#ifdef __CUDACC__
#define HD __host__ __device__ inline
#define KERNEL static __global__
#define LOOP(i, n) for (int i = blockDim.x * blockIdx.x + threadIdx.x; i < (n); i += (n))
#define RUN(f, n, ...)                                                                                                 \
    do                                                                                                                 \
    {                                                                                                                  \
        f<<<((n) + 127) / 128, 128>>>(__VA_ARGS__);                                                                    \
        check(cudaGetLastError());                                                                                     \
    } while (false)
#else
#define HD inline
#define KERNEL inline
#define LOOP(i, n) for (int i = 0; i < (n); i++)
#define RUN(f, n, ...) f(__VA_ARGS__)
#endif

constexpr double pi = 3.14159265358979323846;
HD int flat(int n, int i, int j, int k) { return (i * n + j) * n + k; }
HD Vec vertex(int N, int i, int j, int k)
{
    double x = double(i) / N, y = double(j) / N, z = double(k) / N;
    double b = .08 * 64 * x * (1 - x) * y * (1 - y) * z * (1 - z);
    return {x + b * ::sin(2 * pi * (y + .1 * z)), y + b * ::sin(2 * pi * (z + .1 * x)),
            z + b * ::sin(2 * pi * (x + .1 * y))};
}
// Q1 octants include the exterior panels. Adjacent elements cancel these
// at shared nodes, leaving the prescribed wall flux in D u*.
KERNEL void direct_divergence(Mesh m, Field u, double* y)
{
    LOOP(k, m.ne * 36)
    {
        const int e = k / 36, d = k / 12 % 3, a = k / 4 % 3, b = k / 2 % 2, c = k % 2;
        const int* ids = m.v + 27 * e;
        double flux    = 0.;
        for (int j = 0; j < 4; ++j)
        {
            double t[3];
            t[d]           = a * .5;
            const double s = t[(d + 1) % 3] = .5 * (b + cut(1 + 2 * (j / 2)));
            const double r = t[(d + 2) % 3] = .5 * (c + cut(1 + 2 * (j % 2)));
            Vec v{};
            for (int l = 0; l < 9; l++)
                v = v + u[ids[index(3, d, a, l / 3, l % 3)]] * (shape2(l / 3, s) * shape2(l % 3, r));
            flux += dot(v, metric(m, e, t).area[d]) * .0625;
        }
        const int* q = m.p + 8 * e;
        if (a > 0) add(y + q[index(2, d, a - 1, b, c)], flux);
        if (a < 2) add(y + q[index(2, d, a, b, c)], -flux);
    }
}

// Canonical lattice IDs are only for the independent, serial test fields.
// The actual solver uses the distributed MARS connectivity and ownership.
HD int canonical(int N, int x, int y, int z, int local)
{
    return flat(2 * N + 1, 2 * x + local / 9, 2 * y + local / 3 % 3, 2 * z + local % 3);
}
#ifdef __CUDACC__
KERNEL void assign_ids(int N, int ne, const int* ids, Field pos, int* canonical_ids)
{
    LOOP(k, 27 * ne)
    {
        const Vec a  = pos[ids[27 * (k / 27)]];
        const int id = canonical(N, int(a.x * N + .5), int(a.y * N + .5), int(a.z * N + .5), k % 27);
        atomicMin(canonical_ids + ids[k], id);
    }
}
#endif
KERNEL void deform(int N, int n, const int* gid, int* wall, double* xyz)
{
    LOOP(i, n)
    {
        const int L = 2 * N + 1, id = gid[i];
        if (id == INT_MAX)
        {
            wall[i] = 1;
            xyz[i] = xyz[n + i] = xyz[2 * n + i] = 0.;
            continue;
        }
        const int a = id / (L * L), b = id / L % L, c = id % L;
        wall[i] = a == 0 || a == 2 * N || b == 0 || b == 2 * N || c == 0 || c == 2 * N;
        Vec x{};
        for (int p = a / 2; p <= (a + 1) / 2; p++)
            for (int q = b / 2; q <= (b + 1) / 2; q++)
                for (int r = c / 2; r <= (c + 1) / 2; r++)
                    x = x + vertex(N, p, q, r);
        const double scale = 1. / (1 << ((a % 2) + (b % 2) + (c % 2)));
        xyz[i]             = x.x * scale;
        xyz[n + i]         = x.y * scale;
        xyz[2 * n + i]     = x.z * scale;
    }
}
KERNEL void initial(Mesh m, bool closed, double* v, double* q)
{
    LOOP(i, m.n)
    {
        const Vec a    = m.x[i];
        const double x = pi * a.x, y = pi * a.y, z = pi * a.z;
        if (closed)
        {
            const double b = m.wall[i] ? 0. : ::sin(z) * ::sin(z);
            v[i]           = b * ::sin(x) * ::sin(x) * ::sin(2 * y);
            v[i + m.n]     = -b * ::sin(y) * ::sin(y) * ::sin(2 * x);
            v[i + 2 * m.n] = 0.;
            if (i < m.m) q[i] = 1.25 + a.x * a.y - .3 * a.z;
        }
        else
        {
            v[i]           = ::sin(z) + ::cos(y);
            v[i + m.n]     = ::sin(x) + ::cos(z);
            v[i + 2 * m.n] = ::sin(y) + ::cos(x);
            if (i < m.m)
                q[i] = -::sin(pi * a.z) * ::cos(pi * a.y) - ::sin(pi * a.y) * ::cos(pi * a.x) -
                       ::sin(pi * a.x) * ::cos(pi * a.z);
        }
    }
}
KERNEL void boundary(Mesh m, const double* init, double decay, double* lift)
{
    LOOP(k, 3 * m.n) lift[k] = m.wall[k % m.n] ? decay * init[k] : 0.;
}
std::vector<double> load(std::ifstream& in, int n)
{
    std::vector<double> a(n);
    require(bool(in.read(reinterpret_cast<char*>(a.data()), sizeof(double) * n)), "short reference");
    return a;
}
void run_reference(int N,
         int ranks,
         int ne,
         int n,
         int m,
         const int* ids,
         const int* pid,
         const int* gid,
         const Exchange& ex,
         const char* path)
{
    const int L = 2 * N + 1, V = L * L * L, P = (N + 1) * (N + 1) * (N + 1);
    const int rank = ex.owned.rank;
    Buffer<int> mask(n);
    Buffer<> xyz(3 * n), mass(n), weights(m), left(3 * n), start(3 * n), right(3 * n), q(m), lift(3 * n), res(m);
    RUN(deform, n, N, n, gid, mask.p, xyz.p);
    Mesh mesh{ne, n, m, ids, pid, mask.p, field(xyz.p, n), mass.p, weights.p};
    constexpr double dt = .01, nu = .1;
    Projection flow(mesh, ex, dt, nu);
    // Transporting a constant exposes the net corrected flux at each free Q2 node.
    FixedDiffusion fixed(mesh);
    fixed.setup(mesh);
    ConvectionCache transport(mesh);
    Buffer<> ones(3 * n), net(3 * n);
    ones.put(std::vector<double>(3 * n, 1.).data());
    // Only the test reads fields back. Check owners and all local copies.
    auto copy = [&](const int* a)
    {
        std::vector<int> b(n);
#ifdef __CUDACC__
        check(cudaMemcpy(b.data(), a, n * sizeof(int), cudaMemcpyDeviceToHost));
#else
        std::copy_n(a, n, b.data());
#endif
        return b;
    };
    const auto global = copy(gid), owner = copy(ex.owned.owner), wall = mask.read();
    const auto volume = mass.read(), weight = weights.read();
    int counts[]     = {ne, 0, 0};
    double volumes[] = {0., 0.};
    for (int i = 0; i < n; i++)
    {
        if (owner[i] < 0)
        {
            require(global[i] == INT_MAX, "unowned active node");
            continue;
        }
        require(global[i] >= 0 && global[i] < V && volume[i] > 0., "velocity node");
        if (i < m)
            require(weight[i] > 0. && global[i] % L % 2 == 0 && global[i] / L % L % 2 == 0 &&
                        global[i] / L / L % 2 == 0,
                    "corner");
        if (owner[i] != rank) continue;
        counts[1]++;
        volumes[0] += volume[i];
        if (i < m)
        {
            counts[2]++;
            volumes[1] += weight[i];
        }
    }
    MPI_Allreduce(MPI_IN_PLACE, counts, 3, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, volumes, 2, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    require(counts[0] == N * N * N && counts[1] == V && counts[2] == P, "ownership totals");
    for (double vol : volumes)
        require(std::abs(vol - 1.) < 1.e-12, "volume");
    std::ifstream in(path, std::ios::binary);
    require(bool(in), "cannot open reference");
    for (bool closed : {false, true})
    {
        RUN(initial, n, mesh, closed, left.p, q.p);
#ifdef __CUDACC__
        check(cudaMemcpy(start.p, left.p, 3 * n * sizeof(double), cudaMemcpyDeviceToDevice));
#else
        std::copy_n(left.p, 3 * n, start.p);
#endif
        const auto init = left.read(), q0 = q.read();
        flow.start(left.p);
        auto u = &left, next = &right;
        double previous = 1.e30;
        for (int k = 0; k <= 4; k++)
        {
            const double decay = std::exp(-nu * pi * pi * k * dt);
            if (k)
            {
                RUN(boundary, 3 * n, mesh, start.p, decay, lift.p);
                flow.advance(u->p, q.p, lift.p, next->p);
                std::swap(u, next);
            }
            auto ref = load(in, 3 * V), pref = k ? load(in, P) : std::vector<double>{};
            zero(res.p, m);
            RUN(direct_divergence, 36 * ne, mesh, field(u->p, n), res.p);
            ex.assemble(res.p, 1, true);
            transport.setup(mesh, u->p, fixed, nu);
            transport.apply(mesh, ones.p, net.p, fixed, nu);
            ex.assemble(net.p, 3, false);
            const auto flux = net.read();
            const auto v = u->read(), p = q.read(), d = res.read();
            double norms[] = {0., 0., 0., 0., 0.}, sums[] = {0., 0.};
            for (int i = 0; i < n; i++)
            {
                if (owner[i] < 0) continue;
                int id = global[i];
                for (int j = 0; j < 3; j++)
                {
                    int t = i + j * n;
                    require(std::isfinite(v[t]) && std::isfinite(ref[id + j * V]), "velocity");
                    require(std::isfinite(flux[t]), "nonfinite transported constant");
                    if (!wall[i]) norms[4] = std::max(norms[4], std::abs(flux[t]) / std::pow(volume[i], 2. / 3.));
                    if (wall[i]) require(v[t] == init[t] * decay, "wall");
                    norms[0] = std::max(norms[0], std::abs(v[t] - ref[id + j * V]));
                    norms[3] = std::max(norms[3], std::abs(v[t]));
                    if (owner[i] == rank) sums[0] += .5 * volume[i] * v[t] * v[t];
                }
                if (i >= m) continue;
                int j = flat(N + 1, id / L / L / 2, id / L % L / 2, id % L / 2);
                require(std::isfinite(p[i]) && std::isfinite(d[i]) && (!k || std::isfinite(pref[j])), "pressure");
                norms[1] = std::max(norms[1], std::abs(p[i] - (k ? pref[j] : q0[i])));
                norms[2] = std::max(norms[2], std::abs(d[i]) * N * N);
                if (owner[i] == rank) sums[1] += weight[i] * (p[i] - q0[i]);
            }
            MPI_Allreduce(MPI_IN_PLACE, norms, 5, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
            MPI_Allreduce(MPI_IN_PLACE, sums, 2, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
            require(norms[3] > 0. && sums[0] > 0. && (!closed || sums[0] < previous), "energy");
            previous         = sums[0];
            const double div = norms[2] / norms[3];
            if (!rank)
                std::printf("Q21 %d %s %d %d %d %.9g %.9g %.9g %.9g %.12g %.9g\n", ranks, closed ? "wall" : "abc", k,
                            k ? flow.momentum_iterations : 0, flow.pressure_iterations, norms[0], norms[1], div,
                            std::abs(sums[1]), sums[0], norms[4] / norms[3]);
            require(norms[0] < 1.e-9 && norms[1] < 1.e-9 && div < 1.e-12 && norms[4] / norms[3] < 1.e-12 &&
                        std::abs(sums[1]) < 1.e-12,
                    "field comparison");
        }
    }
    require(in.peek() == std::ifstream::traits_type::eof(), "extra reference data");
}
void run(int N, int ranks, int ne, int n, int m, const int* ids, const int* pid, const int* gid,
         const OwnerExchange& owners, const char* path)
{
    for (HaloMode mode : {HaloMode::owner,HaloMode::direct,HaloMode::overlap})
    {
        if (ranks==1 && mode!=HaloMode::direct) continue;
        HaloExchange ex(owners,mode);
        if (!owners.owned.rank) std::printf("CONTROL %d\n",int(mode));
        run_reference(N,ranks,ne,n,m,ids,pid,gid,ex,path);
    }
}
#ifdef __CUDACC__
void test_cube(int N, int rank, int ranks, const char* path)
{
    using Domain              = ElementDomain<HexTag, double, uint64_t, cstone::execution::Gpu>;
    auto [gn, ge, x, y, z, c] = generateCubeElementPartition<double, uint64_t>(N, rank, ranks);
    Domain::HostCoordsTuple pos{std::move(x), std::move(y), std::move(z)};
    Domain::HostConnectivityTuple conn{std::move(c[0]), std::move(c[1]), std::move(c[2]), std::move(c[3]),
                                       std::move(c[4]), std::move(c[5]), std::move(c[6]), std::move(c[7])};
    Domain domain(pos, conn, rank, ranks, 8, false, 8u);
    Space space(domain, rank, ranks);
    domain.cacheNodeCoordinates();
    Field coords{device_data(domain.getNodeX()), device_data(domain.getNodeY()), device_data(domain.getNodeZ())};
    thrust::device_vector<int> gid(space.n, INT_MAX);
    RUN(assign_ids, 27 * space.ne, N, space.ne, space.velocity_ids(), coords, device_data(gid));
    run(N, ranks, space.ne, space.n, space.m, space.velocity_ids(), space.pressure_ids(), device_data(gid), space.halo,
        path);
}
#else
// The CPU check uses MARS host numbering and real MPI halos on 1, 2 or 4 bricks.
void test_cube(int N, int rank, int ranks, const char* path)
{
    const int L = N + 1, nx = ranks > 1 ? N / 2 : N, ny = ranks == 4 ? N / 2 : N, x0 = (rank % 2) * nx,
              y0 = (rank / 2) * ny;
    std::vector<std::array<int, 8>> elements;
    std::vector<int> owners, peers, pid, origins;
    std::vector<long> corners;
    std::vector<uint8_t> shared;
    for (int r = 0; r < ranks; r++)
        if (r != rank) peers.push_back(r);
    for (int i = 0; i <= nx; i++)
        for (int j = 0; j <= ny; j++)
            for (int k = 0; k <= N; k++)
            {
                corners.push_back(flat(L, i + x0, j + y0, k));
                owners.push_back((ranks > 1 && i + x0 > N / 2) + 2 * (ranks == 4 && j + y0 > N / 2));
                shared.push_back((ranks > 1 && i + x0 == N / 2) || (ranks == 4 && j + y0 == N / 2));
                if (i == nx || j == ny || k == N) continue;
                std::array<int, 8> c{};
                for (int l = 0; l < 8; l++)
                {
                    int t = ((i + l / 4) * (ny + 1) + j + l / 2 % 2) * L + k + l % 2;
                    c[hexCornerIndex(l / 4, l / 2 % 2, l % 2)] = t;
                    pid.push_back(t);
                }
                elements.push_back(c);
                origins.push_back(flat(L, i + x0, j + y0, k));
            }
    const int ne = elements.size(), m = corners.size();
    HODofHandler dof;
    dof.buildDistributedHost(elements, m, 2, corners, owners, std::vector<int>(ne, rank), rank, shared);
    resolveHoDofOwnershipHost(dof.dofShared, dof.dofKey, dof.dofOwner, rank, peers);
    int n = dof.numDof;
    OwnerExchange ex({dof.dofOwner.data(), rank, n}, m);
    ex.velocity.build(n, dof.dofOwner, dof.dofKey, dof.dofBoundary, rank, peers);
    ex.pressure.build(m, dof.dofOwner, dof.dofKey, dof.dofBoundary, rank, peers);
    std::vector<int> gid(n, INT_MAX);
    for (int i = 0; i < ne; i++)
    {
        int id = origins[i];
        for (int j = 0; j < 27; j++)
            gid[dof.elemDof[27 * i + j]] = canonical(N, id / L / L, id / L % L, id % L, j);
    }
    run(N, ranks, ne, n, m, dof.elemDof.data(), pid.data(), gid.data(), ex, path);
}
#endif
} // namespace mars::fem::q21::test
int main(int argc, char** argv)
{
    MPI_Init(&argc, &argv);
    int rank, ranks;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &ranks);
    using namespace mars::fem::q21;
    try
    {
        require(argc == 2 && (ranks == 1 || ranks == 2 || ranks == 4), "expected reference path and 1, 2 or 4 ranks");
#ifdef __CUDACC__
        int devices = 0;
        check(cudaGetDeviceCount(&devices));
        require(devices > 0, "no GPU");
        check(cudaSetDevice(rank % devices));
        char bus[32]{};
        check(cudaDeviceGetPCIBusId(bus, sizeof(bus), rank % devices));
        cudaDeviceProp prop{};
        check(cudaGetDeviceProperties(&prop, rank % devices));
        std::printf("Q21_DEVICE %d %s %s\n", rank, bus, prop.name);
        require(setenv("MARS_OWNERSHIP", "vote", 1) == 0, "cannot select corner ownership");
#endif
        test::test_cube(6, rank, ranks, argv[1]);
#ifdef __CUDACC__
        check(cudaDeviceSynchronize());
#endif
        MPI_Barrier(MPI_COMM_WORLD);
        if (!rank) std::printf("PASS Q21 %d\n", ranks);
    }
    catch (const std::exception& e)
    {
        std::fprintf(stderr, "Rank %d Q21 failed: %s\n", rank, e.what());
        MPI_Abort(MPI_COMM_WORLD, 1);
        return 1;
    }
    return MPI_Finalize();
}
