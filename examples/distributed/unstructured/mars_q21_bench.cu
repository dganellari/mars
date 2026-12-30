#ifdef __CUDACC__
#include "mars.hpp"
#include "backend/distributed/unstructured/domain.hpp"
#endif
#include "backend/distributed/unstructured/utils/mars_generate_cube.hpp"
#include "backend/distributed/unstructured/fem/mars_q21_space.hpp"
#include <fstream>
#include <memory>
#include <string>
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
KERNEL void assign_ids(int N, int ne, const int* ids, Field pos, const int* original, int* canonical_ids)
{
    LOOP(k, 27 * ne)
    {
        const int local = ids[27 * (k / 27)];
        const Vec a     = pos[original ? original[local] : local];
        const int id    = canonical(N, int(a.x * N + .5), int(a.y * N + .5), int(a.z * N + .5), k % 27);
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
// Only owned fields are valid before startFromFields().
KERNEL void spoil_ghosts(Mesh m, Ownership owned, double* v, double* q)
{
    LOOP(i, m.n)
    {
        if (owned.owner[i] < 0 || owned.owns(i)) continue;
        for (int j = 0; j < 3; ++j)
            v[i + j * m.n] = -9.;
        if (i < m.m) q[i] = -9.;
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
double bench_dt           = .01;
constexpr double bench_nu = .1;

void sync_device()
{
#ifdef __CUDACC__
    check(cudaDeviceSynchronize());
#endif
}
void copy_field(double* dst, const double* src, int n)
{
#ifdef __CUDACC__
    check(cudaMemcpy(dst, src, n * sizeof(double), cudaMemcpyDeviceToDevice));
#else
    std::copy_n(src, n, dst);
#endif
}
void together()
{
    sync_device();
    require(MPI_Barrier(MPI_COMM_WORLD) == MPI_SUCCESS, "barrier");
}
void all(double* values, int n, bool sum)
{
    require(MPI_Allreduce(MPI_IN_PLACE, values, n, MPI_DOUBLE, sum ? MPI_SUM : MPI_MAX, MPI_COMM_WORLD) == MPI_SUCCESS,
            "test reduction");
}

// This adapter is used in one extra replay only. Wait for preceding GPU work
// before timing a halo assembly or reduction, then wait for its result.
struct Profile final : Exchange
{
    const Exchange& halo;
    mutable bool active  = false;
    mutable int stage    = 0;
    mutable double begin = 0.;
    // Each stage records total, Q2, Q1 and reductions in ms, then the three call counts.
    mutable double stats[16]{};
    explicit Profile(const Exchange& h)
        : Exchange(h.owned)
        , halo(h)
    {
    }
    void synchronize(double* u, double* q) const override { halo.synchronize(u, q); }
    void start_step()
    {
        active = true;
        stage  = 0;
        begin  = MPI_Wtime();
    }
    void end_step()
    {
        sync_device();
        require(stage == 7, "missing pressure assembly");
        stats[7] += (MPI_Wtime() - begin) * 1000.;
        active = false;
    }
    void assemble(double* x, int fields, bool q1) const override
    {
        if (!active) return halo.assemble(x, fields, q1);
        sync_device();
        const double t = MPI_Wtime();
        // The first Q1 exchange follows local evaluation of D u*. Count that
        // local evaluation in the first stage, the exchange in the second.
        if (q1 && !stage)
        {
            stats[0] += (t - begin) * 1000.;
            stage = 7;
            begin = t;
        }
        halo.assemble(x, fields, q1);
        sync_device();
        stats[stage + (q1 ? 2 : 1)] += (MPI_Wtime() - t) * 1000.;
        stats[stage + (q1 ? 5 : 4)]++;
    }
    SharedNodes velocity_boundary() const override { return halo.velocity_boundary(); }
    mutable double post = 0., split_calls = 0.;
    void start_velocity(double* x) const override
    {
        if (active)
        {
            sync_device();
            post = MPI_Wtime();
            ++split_calls;
        }
        halo.start_velocity(x);
    }
    void finish_velocity(double* x) const override
    {
        halo.finish_velocity(x);
        if (active)
        {
            // This window includes overlapped GPU work. It is not pure MPI time.
            sync_device();
            stats[stage + 1] += (MPI_Wtime() - post) * 1000.;
            stats[stage + 4]++;
        }
    }
    mutable int overlaps = 0;
    void start_pressure(double* x) const override
    {
        if (!active) return halo.start_pressure(x);
        require(stage == 7, "wrong pressure phase");
        sync_device();
        double begin_post = MPI_Wtime();
        halo.start_pressure(x);
        stats[stage + 2] += (MPI_Wtime() - begin_post) * 1000.;
        ++overlaps;
    }
    void finish_pressure(double* x) const override
    {
        if (!active) return halo.finish_pressure(x);
        // Keep the grid interval out of the wait timer.
        sync_device();
        double begin_wait = MPI_Wtime();
        halo.finish_pressure(x);
        sync_device();
        stats[stage + 2] += (MPI_Wtime() - begin_wait) * 1000.;
        stats[stage + 5]++;
    }
    void reduce(double* x, int n) const override { account(x, nullptr, n); }
    void sum_grid(double* x, double* scratch, int n) const override { account(x, scratch, n); }
    void account(double* x, double* scratch, int n) const
    {
        if (active) sync_device();
        const double t = active ? MPI_Wtime() : 0.;
        if (scratch)
            halo.sum_grid(x, scratch, n);
        else
            halo.reduce(x, n);
        if (!active) return;
        sync_device();
        const double time = (MPI_Wtime() - t) * 1000.;
        stats[stage + 3] += time;
        if (stage == 7 && scratch)
        {
            stats[14] += time;
            stats[15]++;
        }
        stats[stage + 6]++;
    }
};

// A single temporary file stores the one-rank final field in lattice order.
// The extra transfer is outside the clocks. No field gathering across ranks.
HD int pressure_index(int N, int id)
{
    const int L = 2 * N + 1;
    return flat(N + 1, id / L / L / 2, id / L % L / 2, id % L / 2);
}
KERNEL void pack_final(Mesh m, int N, int V, const int* gid, const double* u, const double* q, double* out)
{
    LOOP(i, m.n)
    {
        const int id = gid[i];
        if (id < 0 || id >= V) continue;
        for (int j = 0; j < 3; j++)
            out[id + j * V] = u[i + j * m.n];
        if (i < m.m) out[3 * V + pressure_index(N, id)] = q[i];
    }
}
void reference_field(
    bool write, const char* path, Mesh m, int N, int V, const int* gid, const double* u, const double* q, Buffer<>& ref)
{
    if (write)
    {
        require(m.n == V && m.m == ref.n - 3 * V, "one-rank layout");
        ref.put(std::vector<double>(ref.n, NAN).data());
        RUN(pack_final, m.n, m, N, V, gid, u, q, ref.p);
        auto h = ref.read();
        for (double x : h)
            require(std::isfinite(x), "incomplete final field");
        std::ofstream out(path, std::ios::binary);
        out.write(reinterpret_cast<const char*>(h.data()), sizeof(double) * ref.n);
        out.close();
        require(bool(out), "write final field");
    }
    else
    {
        std::ifstream in(path, std::ios::binary);
        require(bool(in), "no one-rank field");
        const auto h = load(in, ref.n);
        require(in.peek() == std::ifstream::traits_type::eof(), "wrong reference length");
        ref.put(h.data());
    }
}

struct Sample
{
    double count_v, count_p, volume, weight, energy, gauge;
    double u, q, div, speed, flux;
    int bad;
};
constexpr int groups = 1024;
HD bool finite_value(double v) { return ::fabs(v) < 1.e100; }
KERNEL void sample_solution(Mesh m,
                            Ownership own,
                            int N,
                            int V,
                            const int* gid,
                            const double* u,
                            const double* q,
                            const double* lift,
                            const double* q0,
                            const double* d,
                            const double* net,
                            const double* ref,
                            Sample* out)
{
    LOOP(t, groups)
    {
        Sample s{};
        const int L = 2 * N + 1;
        for (int i = t; i < m.n; i += groups)
        {
            const int id = gid[i];
            if (own.owner[i] < 0)
            {
                if (id != INT_MAX) s.bad = 1;
                continue;
            }
            if (id < 0 || id >= V || !(m.mass[i] > 0.) || !finite_value(m.mass[i]))
            {
                s.bad = 1;
                continue;
            }
            if (own.owner[i] == own.rank)
            {
                s.count_v++;
                s.volume += m.mass[i];
            }
            for (int j = 0; j < 3; j++)
            {
                const int k      = i + j * m.n;
                const double val = u[k], r = ref ? ref[id + j * V] : val;
                if (!finite_value(val) || !finite_value(r) || !finite_value(net[k]) || (m.wall[i] && val != lift[k]))
                    s.bad = 1;
                s.speed = ::fmax(s.speed, ::fabs(val));
                s.u     = ::fmax(s.u, ::fabs(val - r));
                if (!m.wall[i]) s.flux = ::fmax(s.flux, ::fabs(net[k]) / ::pow(m.mass[i], 2. / 3.));
                if (own.owner[i] == own.rank) s.energy += .5 * m.mass[i] * val * val;
            }
            if (i >= m.m) continue;
            const double r = ref ? ref[3 * V + pressure_index(N, id)] : q[i];
            if (id % L % 2 || id / L % L % 2 || id / L / L % 2 || !(m.weight[i] > 0.) || !finite_value(m.weight[i]) ||
                !finite_value(d[i]) || !finite_value(q[i]) || !finite_value(q0[i]) || !finite_value(r))
                s.bad = 1;
            s.q   = ::fmax(s.q, ::fabs(q[i] - r));
            s.div = ::fmax(s.div, ::fabs(d[i]) * N * N);
            if (own.owner[i] == own.rank)
            {
                s.count_p++;
                s.weight += m.weight[i];
                s.gauge += m.weight[i] * (q[i] - q0[i]);
            }
        }
        out[t] = s;
    }
}

struct Audit
{
    FixedDiffusion fixed;
    ConvectionCache transport;
    Buffer<> d, ones, net, ref;
    Buffer<Sample> samples;
    Audit(Mesh m, int V, int P)
        : fixed(m)
        , transport(m)
        , d(m.m)
        , ones(3 * m.n)
        , net(3 * m.n)
        , ref(3 * V + P)
        , samples(groups)
    {
        fixed.setup(m);
        ones.put(std::vector<double>(3 * m.n, 1.).data());
    }
    double verify(int trial,
                  bool compare,
                  Mesh m,
                  const Exchange& ex,
                  int N,
                  int V,
                  int P,
                  const int* gid,
                  const double* u,
                  const double* q,
                  const double* lift,
                  const double* q0)
    {
        zero(d.p, m.m);
        RUN(direct_divergence, 36 * m.ne, m, field(u, m.n), d.p);
        ex.assemble(d.p, 1, true);
        transport.setup(m, u, fixed, bench_nu);
        transport.apply(m, ones.p, net.p, fixed, bench_nu);
        ex.assemble(net.p, 3, false);
        RUN(sample_solution, groups, m, ex.owned, N, V, gid, u, q, lift, q0, d.p, net.p, compare ? ref.p : nullptr,
            samples.p);
        double total[] = {double(m.ne), 0., 0., 0., 0., 0., 0.}, mx[5]{};
        for (auto s : samples.read())
        {
            require(!s.bad, "invalid field, boundary or node");
            total[1] += s.count_v;
            total[2] += s.count_p;
            total[3] += s.volume;
            total[4] += s.weight;
            total[5] += s.energy;
            total[6] += s.gauge;
            mx[0] = std::max(mx[0], s.u);
            mx[1] = std::max(mx[1], s.q);
            mx[2] = std::max(mx[2], s.div);
            mx[3] = std::max(mx[3], s.speed);
            mx[4] = std::max(mx[4], s.flux);
        }
        all(total, 7, true);
        all(mx, 5, false);
        require(total[0] == N * N * N && total[1] == V && total[2] == P, "wrong domain size");
        require(std::abs(total[3] - 1.) < 1.e-12 && std::abs(total[4] - 1.) < 1.e-12, "volume");
        require(mx[3] > 0. && total[5] > 0., "empty solution");
        double div = mx[2] / mx[3], flux = mx[4] / mx[3], gauge = std::abs(total[6]);
        if (!ex.owned.rank)
        {
            std::printf("AUDIT %d %d %.12g %.12g %.12g %.12g %.12g %.15g %.12g\n", trial, int(compare), mx[0], mx[1],
                        div, flux, gauge, total[5], mx[3]);
            std::fflush(stdout);
        }
        require(mx[0] < 1.e-9 && mx[1] < 1.e-9 && div < 1.e-12 && flux < 1.e-12 && gauge < 1.e-12, "audit");
        return total[5];
    }
};

struct ScaleOptions
{
    bool enabled = false, closed = false, continuous = false, write = false;
    double begin = 0.;
};
ScaleOptions bench;
constexpr int block_steps = 4, warm = 8, duration = 128;
void time_cube(int N,
               int ranks,
               int ne,
               int n,
               int m,
               const int* ids,
               const int* pid,
               const int* gid,
               const OwnerExchange& owners,
               const char* path)
{
    const int L = 2 * N + 1, V = L * L * L, P = (N + 1) * (N + 1) * (N + 1), rank = owners.owned.rank;
    Buffer<int> mask(n);
    Buffer<> mass(n), weight(m), xyz(3 * n), left(3 * n), right(3 * n), q(m), lift(3 * n), start(3 * n), q0(m);
    RUN(deform, n, N, n, gid, mask.p, xyz.p);
    Mesh mesh{ne, n, m, ids, pid, mask.p, field(xyz.p, n), mass.p, weight.p};
    HaloExchange direct(owners, HaloMode::direct);
    direct.prescribed(mask.p);
    std::vector<double> slots(6 * ranks);
    direct.report(slots.data() + 6 * rank);
    all(slots.data(), 6 * ranks, true);
    if (!rank)
        for (int i = 0; i < ranks; ++i)
        {
            const double* r = slots.data() + 6 * i;
            std::printf("SLOTS %d %.0f %.0f %.0f %.0f %.0f %.0f\n", i, r[0], r[1], r[2], r[3], r[4], r[5]);
        }
    sync_device();
    double common = (MPI_Wtime() - bench.begin) * 1000.;
    all(&common, 1, false);
    std::vector<double> split(3 * ranks);
    split[3 * rank]     = ne;
    split[3 * rank + 1] = n;
    split[3 * rank + 2] = m;
    all(split.data(), 3 * ranks, true);
    if (!rank)
    {
        std::printf("CASE %d %d %s %d %d %.17g %.17g\n", N, ranks, bench.closed ? "wall" : "abc", V, P, bench_dt,
                    bench_nu);
        for (int r = 0; r < ranks; r++)
            std::printf("PART %d %.0f %.0f %.0f\n", r, split[3 * r], split[3 * r + 1], split[3 * r + 2]);
        std::printf("COMMON %.9f\n", common);
    }
    together();
    const int cells        = (N + 2) / 4;
    constexpr int cfg[][3] = {{1, 8, 3}, {1, 6, 6}, {1, 6, 6}, {1, 6, 6}};
    constexpr int variants = sizeof(cfg) / sizeof(cfg[0]);
    const auto mode        = ranks > 4 ? MomentumSchedule::overlap_input : MomentumSchedule::direct;
    auto configure         = [&](Projection& solve)
    {
        solve.set_pressure_box({{0., 0., 0.}, {1., 1., 1.}, cells});
        solve.set_pressure_sweeps(4);
        solve.set_local_momentum_sweeps(8);
    };
    auto tag = [&](int id, int trial)
    {
        if (!rank) std::printf("ARM %d %d %d %d %d %d %d\n", id, trial, cells, 4, id, 1, int(mode));
    };
    if (!rank)
        for (int i = 0; i < variants; ++i)
            std::printf("PARAM %d %d %d %d %d\n", i, cfg[i][0], cfg[i][1], cfg[i][2], int(ranks > 1));
    std::unique_ptr<Projection> arms[2];
    Buffer<> second_mass(n), second_weight(m);
    Mesh other   = mesh;
    other.mass   = second_mass.p;
    other.weight = second_weight.p;
    for (int id = 0; id < 2; ++id)
    {
        tag(id, -1);
        together();
        double built = MPI_Wtime();
        arms[id]     = std::make_unique<Projection>(id ? other : mesh, direct, bench_dt, bench_nu);
        configure(*arms[id]);
        if (id && ranks > 1) arms[id]->prepare_grid(N, gid);
        arms[id]->set_momentum_schedule(mode);
        sync_device();
        double setup = (MPI_Wtime() - built) * 1000.;
        all(&setup, 1, false);
        if (!rank) std::printf("SETUP %.9f\n", setup);
    }
    Audit audit(mesh, V, P);
    auto check_state = [&](int code, int k, bool compare, const double* u)
    {
        if (compare && (bench.continuous || !code))
        {
            const std::string file = std::string(path) + "-" + std::to_string(k) + ".bin";
            reference_field(bench.write, file.c_str(), mesh, N, V, gid, u, q.p, audit.ref);
        }
        return audit.verify(code, compare, mesh, owners, N, V, P, gid, u, q.p, lift.p, q0.p);
    };

    auto trajectory = [&](int id, int trial, Projection& solve, Profile* profile)
    {
        tag(id, trial);
        int sweeps          = ranks > 1 && id ? 2 : 0;
        const bool additive = sweeps && id == 3;
        solve.configure_ring(sweeps != 0, id >= 2, additive, profile != nullptr);
        if (!rank) std::printf("GRID %d %d %d %d\n", id, trial, id && ranks > 1 ? 8 : 0, sweeps);
        if (!rank) std::printf("TENSOR %d %d %d\n", id, trial, int(sweeps && id >= 2));
        if (!rank) std::printf("DELAY %d %d %d %d\n", id, trial, additive ? 6 : 0, int(additive));
        solve.shift(1.);
        solve.tune(1.90, .30, 1.);
        direct.tune(true, true);
        const bool mild = ranks > 1;
        solve.set_schedule(mild ? cfg[id][2] * .01 : 0., ranks > 1 && cfg[id][0]);
        solve.set_local_momentum_sweeps(mild ? cfg[id][1] : 8);
        if (!rank)
            std::printf("SCHEDULE %d %d %d %d %d\n", id, trial, int(ranks > 1 && cfg[id][0]), mild ? cfg[id][1] : 8,
                        mild ? cfg[id][2] : 3);
        const bool shared = ranks > 1;
        solve.set_jump(shared ? .40 : 0., shared ? .15 : 0., .25);
        solve.set_pressure_sweeps(4);
        solve.set_arnoldi_norm(ArnoldiNorm::gram);
        solve.set_momentum_schedule(mode);
        together();
        double begin = MPI_Wtime();
        Stepper state(solve, left, q, lift, right);
        ProjectionFlow flow(state);
        if (!trial)
        {
            RUN(initial, n, mesh, bench.closed, left.p, q.p);
            flow.startFromFields();
            if (!id || bench.continuous)
            {
                copy_field(start.p, left.p, 3 * n);
                copy_field(q0.p, q.p, m);
            }
        }
        else
        {
            flow.resume(
                [&](Stepper& fields)
                {
                    copy_field(fields.velocity().p, start.p, 3 * n);
                    copy_field(fields.pressure().p, q0.p, m);
                    return true;
                });
        }
        sync_device();
        double start_ms = (MPI_Wtime() - begin) * 1000.;
        double previous = 0.;
        if (bench.continuous)
        {
            RUN(boundary, 3 * n, mesh, start.p, 1., lift.p);
            previous = check_state(0, 0, false, left.p);
        }
        together();
        const auto retries = solve.norm_retries();
        const double t     = MPI_Wtime();
        auto advance       = [&](int k)
        {
            if (profile) profile->start_step();
            const double decay = std::exp(-bench_nu * pi * pi * k * bench_dt);
            RUN(boundary, 3 * n, mesh, start.p, decay, lift.p);
            require(flow.step(), "projection did not converge");
            if (profile) profile->end_step();
        };
        // The long run never indexes the four-step timing array. Keep one
        // continuous trajectory, with one full-field check at each endpoint.
        if (bench.continuous)
        {
            int k = 0;
            for (int end : {4, 32, 64, 96, duration})
            {
                do
                {
                    advance(++k);
                    if (!rank) std::printf("STEP %d %d %d\n", k, solve.momentum_iterations, solve.pressure_iterations);
                    const double energy = check_state(k, k, k == end, state.velocity().p);
                    require(!bench.closed || energy < previous, "closed cube gained kinetic energy");
                    previous = energy;
                } while (k < end);
            }
            sync_device();
            double elapsed = (MPI_Wtime() - begin) * 1000.;
            all(&elapsed, 1, false);
            require(k == duration && state.velocity().p == left.p && elapsed > 0., "unexpected long run");
            if (!rank) solve.report_pairs();
            if (!rank) std::printf("LONG %d %.9f\n", duration, elapsed);
            return;
        }
        int its[2 * block_steps]{};
        for (int k = 1; k <= block_steps; k++)
        {
            advance(k);
            its[2 * k - 2] = solve.momentum_iterations;
            its[2 * k - 1] = solve.pressure_iterations;
        }
        sync_device();
        double times[] = {start_ms, (MPI_Wtime() - t) * 1000., (MPI_Wtime() - begin) * 1000.};
        all(times, 3, false);
        require(state.velocity().p == left.p && times[1] > 0., "unexpected final state");
        if (!rank)
        {
            solve.report_pairs();
            std::printf("BLOCK %d %.9f %.9f %.9f", trial, times[0], times[1], times[2]);
            for (int i : its)
                std::printf(" %d", i);
            std::printf(" %llu\n", solve.norm_retries() - retries);
            std::fflush(stdout);
        }
        check_state(trial, block_steps, true, left.p);
    };
    try
    {
        trajectory(0, 0, *arms[0], nullptr);
        bench.write = false;
        for (int id = 1; id < variants; ++id)
            trajectory(id, 0, *arms[id != 0], nullptr);
    }
    catch (const std::exception& e)
    {
        std::fprintf(stderr, "Rank %d trajectory failure %s\n", rank, e.what());
        std::fflush(stderr);
        MPI_Abort(MPI_COMM_WORLD, 1);
        throw;
    }
    if (bench.continuous) return;
    // Two balanced cycles. Each arm appears in each slot twice.
    constexpr int order[] = {0, 1, 3, 2};
    for (int r = 1; r <= warm; ++r)
    {
        for (int i = 0; i < 4; ++i)
        {
            const int id = (order[r <= 4 ? i : 3 - i] + r - 1) % variants;
            trajectory(id, r, *arms[id != 0], nullptr);
        }
    }
    arms[0].reset();
    arms[1].reset();
    for (int id = 0; id < variants; ++id)
    {
        Profile trace(direct);
        Projection instrumented(mesh, trace, bench_dt, bench_nu);
        configure(instrumented);
        if (id && ranks > 1) instrumented.prepare_grid(N, gid);
        instrumented.set_momentum_schedule(mode);
        trajectory(id, warm + 1, instrumented, &trace);
        if (id && ranks > 1)
        {
            std::vector<double> phases(8 * ranks);
            instrumented.ring_data(phases.data() + rank * 8);
            all(phases.data(), 8 * ranks, true);
            if (!rank)
                for (int r = 0; r < ranks; ++r)
                {
                    std::printf("PHASE %d %d", id, r);
                    for (int j = 0; j < 8; ++j)
                        std::printf(" %.9f", phases[r * 8 + j]);
                    std::printf("\n");
                }
        }
        double counts[3] = {trace.split_calls, double(trace.split_calls > 0.), double(trace.overlaps)};
        all(counts, 3, true);
        if (!rank) std::printf("SPLIT %d %.0f %.0f %.0f\n", id, counts[0], counts[1], counts[2]);
        std::vector<double> data(16 * ranks);
        std::copy_n(trace.stats, 16, data.data() + rank * 16);
        all(data.data(), 16 * ranks, true);
        if (!rank)
        {
            for (int r = 0; r < ranks; r++)
            {
                std::printf("PROFILE %d", r);
                for (int l = 0; l < 16; l++)
                    std::printf(" %.9f", data[16 * r + l]);
                std::printf("\n");
            }
            std::fflush(stdout);
        }
    }
}

void run(int N,
         int ranks,
         int ne,
         int n,
         int m,
         const int* ids,
         const int* pid,
         const int* gid,
         const OwnerExchange& owners,
         const char* path)
{
    time_cube(N, ranks, ne, n, m, ids, pid, gid, owners, path);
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
    require(ranks == 1 || domain.sfcOwnership(), "wrong mesh ownership");
    Space space(domain, rank, ranks);
    if (!rank) std::printf("SFC_ACTIVE %d\n", int(ranks > 1 && domain.sfcOwnership()));
    domain.cacheNodeCoordinates();
    Field coords{device_data(domain.getNodeX()), device_data(domain.getNodeY()), device_data(domain.getNodeZ())};
    thrust::device_vector<int> gid(space.n, INT_MAX);
    RUN(assign_ids, 27 * space.ne, N, space.ne, space.velocity_ids(), coords, space.mesh_corners(), device_data(gid));
    run(N, ranks, space.ne, space.n, space.m, space.velocity_ids(), space.pressure_ids(), device_data(gid), space.halo,
        path);
}
#else
// Use only touching bricks as peers, including those sharing a corner.
void test_cube(int N, int rank, int ranks, const char* path)
{
    const auto grid = factorRankGrid(ranks);
    const int px = grid[2], py = grid[1], pz = grid[0], L = N + 1;
    const int x = rank % px, y = rank / px % py, z = rank / (px * py);
    const int x0 = N * x / px, y0 = N * y / py, z0 = N * z / pz;
    const int nx = N * (x + 1) / px - x0, ny = N * (y + 1) / py - y0, nz = N * (z + 1) / pz - z0;
    std::vector<std::array<int, 8>> elements;
    std::vector<int> owners, peers, pid, origins;
    std::vector<long> corners;
    std::vector<uint8_t> shared;
    for (int k = std::max(0, z - 1); k <= std::min(pz - 1, z + 1); ++k)
        for (int j = std::max(0, y - 1); j <= std::min(py - 1, y + 1); ++j)
            for (int i = std::max(0, x - 1); i <= std::min(px - 1, x + 1); ++i)
            {
                const int peer = (k * py + j) * px + i;
                if (peer != rank) peers.push_back(peer);
            }
    for (int i = 0; i <= nx; i++)
        for (int j = 0; j <= ny; j++)
            for (int k = 0; k <= nz; k++)
            {
                corners.push_back(flat(L, i + x0, j + y0, k + z0));
                const int owner = rank - (i == 0 && x > 0) - px * (j == 0 && y > 0) - px * py * (k == 0 && z > 0);
                owners.push_back(owner);
                shared.push_back(owner != rank || (i == nx && x + 1 < px) || (j == ny && y + 1 < py) ||
                                 (k == nz && z + 1 < pz));
                if (i == nx || j == ny || k == nz) continue;
                std::array<int, 8> c{};
                for (int l = 0; l < 8; l++)
                {
                    int t = ((i + l / 4) * (ny + 1) + j + l / 2 % 2) * (nz + 1) + k + l % 2;
                    c[hexCornerIndex(l / 4, l / 2 % 2, l % 2)] = t;
                    pid.push_back(t);
                }
                elements.push_back(c);
                origins.push_back(flat(L, i + x0, j + y0, k + z0));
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
        require(argc == 6 && ranks > 0 && ranks <= 8 && (ranks & (ranks - 1)) == 0,
                "expected reference path and a power of two from 1 to 8 ranks");
#ifdef __CUDACC__
        int devices = 0;
        check(cudaGetDeviceCount(&devices));
        require(devices > 0, "no GPU");
        const char* l    = std::getenv("SLURM_LOCALID");
        const char* host = std::getenv("SLURMD_NODENAME");
        require(l && host, "missing Slurm placement");
        const int gpu = std::stoi(l) % devices;
        check(cudaSetDevice(gpu));
        char bus[32]{};
        check(cudaDeviceGetPCIBusId(bus, sizeof(bus), gpu));
        cudaDeviceProp prop{};
        check(cudaGetDeviceProperties(&prop, gpu));
        std::printf("Q21_DEVICE %d %s %s %s\n", rank, host, bus, prop.name);
        require(setenv("MARS_OWNERSHIP", "sfc", 1) == 0, "cannot select ownership");
#endif
        const int N = std::stoi(argv[2]);
        const std::string flow(argv[3]), kind(argv[4]), mode(argv[5]);
        require(N >= 4 && N <= 64 && N % 4 == 0 && (flow == "abc" || flow == "wall") &&
                    (kind == "scale" || kind == "long") && (mode == "write" || mode == "read") &&
                    (mode != "write" || ranks == 1),
                "bad benchmark arguments");
        test::bench = {true, flow == "wall", kind == "long", mode == "write", 0.};
        test::together();
        test::bench.begin = MPI_Wtime();
        test::test_cube(N, rank, ranks, argv[1]);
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
