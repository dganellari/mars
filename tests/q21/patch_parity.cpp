#include "backend/distributed/unstructured/utils/mars_generate_cube.hpp"
#include "backend/distributed/unstructured/fem/mars_q21_space.hpp"
#include <cstdio>
using namespace mars::fem::q21;
int main(int argc, char** argv)
{
    MPI_Init(&argc, &argv);
    int me, nr;
    MPI_Comm_rank(MPI_COMM_WORLD, &me);
    MPI_Comm_size(MPI_COMM_WORLD, &nr);
    require(nr == 8, "eight ranks");
    constexpr int L = 129, W = 17, n = W * W * W;
    for (int test = 0; test < 3; test++)
    {
        std::vector<int> gid;
        for (int i = 1; i < 128; i += 3)
            for (int j = 1; j < 128; j += 4)
                for (int k = 1; k < 128; k += 5)
                {
                    int owner = test == 0 ? i / 16 : 4 * (i / 64) + 2 * (j / 64) + k / 64;
                    if (test == 2 && (i + j + k) % 17 == 0) owner = (owner + 2) % 8;
                    if (owner == me) gid.push_back((i * L + j) * L + k);
                }
        Mesh mesh{};
        mesh.n = gid.size();
        std::vector<int> wall(mesh.n);
        mesh.wall = wall.data();
        std::vector<double> mass(mesh.n, 1.), scale(mesh.n, 1.), r(3 * mesh.n), z(r.size()), ref(r.size());
        mesh.mass = mass.data();
        for (size_t i = 0; i < r.size(); i++)
            r[i] = sin(i + me * .1);
        std::vector<double> table(4096), a(27 * n, .005), b(3 * n), all(3 * n), x(3 * n), y(3 * n);
        for (int i = 0; i < n; ++i)
            a[27 * i + 13] = 1.;
        CoarseMap c{W, 8, n, gid.data(), table.data()};
        composite_basis(c);
        Ring ring;
        ring.setup(mesh, c, me, nr, b.data(), all.data());
        std::fill(b.begin(), b.end(), 0.);
        restrict_rhs(mesh, c, scale.data(), r.data(), b.data());
        MPI_Allreduce(b.data(), all.data(), 3 * n, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
        Patches patches(n);
        patches.setup(mesh, c);
        std::vector<double> reduced(3 * n);
        patches.apply(mesh, c, scale.data(), r.data(), reduced.data());
        for (int i = 0; i < 3 * n; i++)
            require(std::abs(reduced[i] - b[i]) < 1.e-12, "tensor local mismatch");
        b.swap(reduced);
        ring.sum(me, n, b.data());
        auto apply = [&](double* rhs, double* out)
        {
            coarse_relax(c, a.data(), rhs, nullptr, y.data());
            coarse_relax(c, a.data(), rhs, y.data(), x.data());
            inject_grid(mesh, c, x.data(), scale.data(), out);
        };
        apply(b.data(), z.data());
        apply(all.data(), ref.data());
        double err = 0., maxerr;
        for (size_t i = 0; i < z.size(); ++i)
        {
            require(std::isfinite(z[i] - ref[i]), "bad value");
            err = std::max(err, std::abs(z[i] - ref[i]));
        }
        MPI_Allreduce(&err, &maxerr, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
        require(maxerr < 1.e-12, "ring action mismatch");
        if (!me)
            std::printf("PASS pattern %d max error %.3e rank0 peers %zu slots %d/%d\n", test, maxerr,
                        ring.messages->peer.size(), ring.sent, ring.received);
    }
    MPI_Finalize();
}
