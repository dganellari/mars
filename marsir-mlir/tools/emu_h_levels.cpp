#include "emu_bp_stage.h"
#include "emu_cellwise_mesh.h"
#include "backend/distributed/unstructured/solvers/mars_cellwise_h_transfer.hpp"
#include <numeric>

using D   = Desc<double>;
using Map = Desc<int64_t>;
extern "C"
{
    void _mlir_ciface_masked_residual_p1(
        Desc<int32_t>*, Desc<int8_t>*, Desc<int32_t>*, Desc<int32_t>*, Desc<int8_t>*, Desc<int8_t>*, D*, D*, D*);
    void _mlir_ciface_h_apply(D*, D*, D*);
    void _mlir_ciface_h_prolong(Map*, D*, D*, D*);
    void _mlir_ciface_h_prolong_add(Map*, D*, D*, D*);
    void _mlir_ciface_h_restrict(Map*, D*, D*, D*);
}

int main()
{
    using Mesh = CellwiseMesh<1>;
    auto mesh  = Mesh::random(29, 0, 143);
    std::vector<int32_t> elements{3, 0, 26, 17, 1};
    std::vector<double> masked(mesh.values.size(), -17), reference = masked;
    auto de = descriptor(elements), eo = descriptor(mesh.edge_of), vo = descriptor(mesh.vert_of);
    auto fc = descriptor(mesh.face_code), ed = descriptor(mesh.edge_dir), vd = descriptor(mesh.vert_dir);
    auto rhs = descriptor(mesh.values), y = descriptor(mesh.a), dest = descriptor(masked);
    for (int e : elements)
        for (int i = 0; i < 8; ++i)
            reference[e * 8 + i] =
                ((mesh.dirichlet_mask(e) >> Mesh::bit(i)) & 1u) ? 0 : mesh.values[e * 8 + i] - mesh.a[e * 8 + i];
    blocks(128, 1, [&] { _mlir_ciface_masked_residual_p1(&de, &fc, &eo, &vo, &ed, &vd, &rhs, &y, &dest); });
    for (size_t i = 0; i < masked.size(); ++i)
        equal(masked[i], reference[i], "masked Q1 residual");
    namespace h = mars::cellwise::h_coarse;
    h::Grid grid{4, 2, 6};
    int cells = grid.elements(), fine = cells * 8, coarse = cells;
    std::vector<int64_t> map(cells);
    std::vector<double> weights(512), u(coarse), v(fine), pu(fine), r(coarse), apu(fine), rap(coarse);
    std::vector<double> matrix(8 * fine);
    for (int j = 0; j < cells; ++j)
        map[j] = grid.fine_element(j / 8, j % 8);
    for (int j = 0; j < 512; ++j)
        weights[j] = h::weight(j / 64, j / 8 % 8, j % 8);
    for (int j = 0; j < coarse; ++j)
        u[j] = (j % 19 - 8) * 0.25;
    for (int j = 0; j < fine; ++j)
        v[j] = (j % 23 - 11) * 0.125;
    for (int j = 0; j < 8 * fine; ++j)
        matrix[j] = (j % 17 - 7) * 0.5;
    auto dm = descriptor(map);
    auto dw = descriptor(weights), du = descriptor(u), dv = descriptor(v), dp = descriptor(pu), dr = descriptor(r);
    auto da = descriptor(matrix), dap = descriptor(apu), drap = descriptor(rap);
    blocks(256, 2, [&] { _mlir_ciface_h_prolong(&dm, &dw, &du, &dp); });
    blocks(256, 1, [&] { _mlir_ciface_h_restrict(&dm, &dw, &dv, &dr); });
    for (int i = 0; i < fine; ++i)
        equal(pu[i], h::prolong_value(u.data(), grid, i), "P");
    for (int i = 0; i < coarse; ++i)
        equal(r[i], h::restrict_value(v.data(), grid, i), "R");
    equal(std::inner_product(u.begin(), u.end(), r.begin(), 0.0),
          std::inner_product(v.begin(), v.end(), pu.begin(), 0.0), "R = transpose(P)");
    blocks(256, 2, [&] { _mlir_ciface_h_apply(&da, &dp, &dap); });
    blocks(256, 1, [&] { _mlir_ciface_h_restrict(&dm, &dw, &dap, &drap); });
    std::vector<double> expected(fine);
    for (int i = 0; i < fine; ++i)
    {
        for (int j = 0; j < 8; ++j)
            expected[i] += matrix[j * fine + i] * h::prolong_value(u.data(), grid, (i / 8) * 8 + j);
        equal(apu[i], expected[i], "A P");
    }
    for (int i = 0; i < coarse; ++i)
        equal(rap[i], h::restrict_value(expected.data(), grid, i), "R A P");
    blocks(256, 2, [&] { _mlir_ciface_h_prolong_add(&dm, &dw, &du, &dp); });
    for (int i = 0; i < fine; ++i)
        equal(pu[i], 2 * h::prolong_value(u.data(), grid, i), "P add");
    puts("PASS generated Q1 matrix, transfers, adjoint and Galerkin action");
}
