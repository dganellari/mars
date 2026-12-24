#include "emu_pmg_common.h"

namespace
{
using Stage =
    void(DR*, DR*, DR*, D32*, D32*, D8*, D32*, D32*, D32*, D32*, D32*, D32*, D32*, D32*, DR*, DR*, DR*, double, double);
extern "C"
{
    Stage CI(cheb_open_zero_p3), CI(cheb_open_add_p3), CI(cheb_close_zero_p3), CI(cheb_close_add_p3);
    void CI(restrict_residual_p3)(D32*, D32*, DR*, DR*, DR*, DR*);
    int64_t TH(cheb_open_zero_p3)(), TH(cheb_open_add_p3)(), TH(cheb_close_zero_p3)(), TH(cheb_close_add_p3)(),
        TH(restrict_residual_p3)();
}
using Mesh = CellwiseMesh<3, double>;
void compare(int ghosts, bool from_zero, const std::vector<int32_t>& selected, unsigned seed)
{
    Mesh m    = Mesh::random(10, ghosts, seed);
    auto list = selected;
    std::vector<int32_t> packed(m.E);
    for (int e = 0; e < m.E; ++e)
        packed[e] = (int32_t)m.dirichlet_mask(e);
    auto d = random_vector(m.E * 64, 49), x = random_vector(m.E * 64, 97);
    auto refx = x, refd = d;
    D32 dl = desc(list), fn = desc(m.face_nbr), eo = desc(m.edge_of), eoff = desc(m.edge_off), eent = desc(m.edge_ent),
        vo = desc(m.vert_of), voff = desc(m.vert_off), vent = desc(m.vert_ent), cnt = desc(m.counting),
        bits = desc(packed);
    D8 fc    = desc(m.face_code);
    DR b = desc(m.values), gh = desc(m.ghost), diag = desc(m.diag), dd = desc(d), dx = desc(x);
    std::vector<double> y;
    for (int i = 0; i < 2; ++i)
    {
        y               = random_vector(m.E * 64, 56 + i);
        bool zero       = from_zero && !i;
        m.minus         = zero ? std::vector<double>{} : y;
        const double c1 = i ? .375 : 0., c2 = i ? .73 : 1.49;
        for (int e : list)
        {
            std::vector<double> sums;
            m.stage(e, sums);
            for (int l = 0; l < 64; ++l)
            {
                int t    = e * 64 + l;
                double z = (m.dirichlet_mask(e) >> Mesh::bit(l)) & 1u ? 0. : sums[l] / m.diag[t];
                refd[t]  = i ? c1 * refd[t] + c2 * z : c2 * z;
                refx[t]  = zero ? refd[t] : refx[t] + refd[t];
            }
        }
        auto saved    = d;
        Stage* kernel = i ? (from_zero ? CI(cheb_close_zero_p3) : CI(cheb_close_add_p3))
                          : (from_zero ? CI(cheb_open_zero_p3) : CI(cheb_open_add_p3));
        DR dy         = desc(y);
        emulate(128, (list.size() + 3) / 4,
                [&] {
                    kernel(&b, &gh, &dy, &dl, &fn, &fc, &eo, &eoff, &eent, &vo, &voff, &vent, &cnt, &bits, &diag, &dd,
                           &dx, c1, c2);
                });
        report(i ? "second update" : "first update", 3, differ(x, refx), x.size());
        report(i || from_zero ? "untouched d" : "live d", 3, differ(d, (i || from_zero) ? saved : refd), d.size());
    }
    auto matrix = random_vector(8, 59), out = random_vector(8 * m.E, 32), ref = out;
    std::vector<double> r(64), t(32), s(16);
    for (int e : list)
    {
        for (int l = 0; l < 64; ++l)
            r[l] = (m.dirichlet_mask(e) >> Mesh::bit(l)) & 1u ? 0. : m.values[64 * e + l] - y[64 * e + l];
        for (int j = 0; j < 16; ++j)
            for (int k = 0; k < 2; ++k)
            {
                double a = 0;
                for (int l = 0; l < 4; ++l)
                    a += matrix[4 * k + l] * r[4 * j + l];
                t[2 * j + k] = a;
            }
        for (int j = 0; j < 4; ++j)
            for (int k = 0; k < 2; ++k)
                for (int q = 0; q < 2; ++q)
                {
                    double a = 0;
                    for (int l = 0; l < 4; ++l)
                        a += matrix[4 * k + l] * t[(4 * j + l) * 2 + q];
                    s[(2 * j + k) * 2 + q] = a;
                }
        for (int k = 0; k < 2; ++k)
            for (int q = 0; q < 4; ++q)
            {
                double a = 0;
                for (int l = 0; l < 4; ++l)
                    a += matrix[4 * k + l] * s[4 * l + q];
                ref[e * 8 + 4 * k + q] = a;
            }
    }
    DR M = desc(matrix), dy = desc(y), dest = desc(out);
    emulate(128, (list.size() + 3) / 4, [&] { CI(restrict_residual_p3)(&dl, &bits, &M, &b, &dy, &dest); });
    report("masked restrict", 3, differ(out, ref), out.size());
}
} // namespace
int main()
{
    if (TH(cheb_open_zero_p3)() != 128 || TH(cheb_open_add_p3)() != 128 || TH(cheb_close_zero_p3)() != 128 ||
        TH(cheb_close_add_p3)() != 128 || TH(restrict_residual_p3)() != 128)
        return 2;
    for (bool zero : {true, false})
    {
        compare(4, zero, {3, 0, 9, 5, 7}, 2029);
        compare(0, zero, {7, 1, 6, 2}, 504);
        compare(0, zero, {}, 115);
    }
    if (!failed) std::puts("PASS generated p3_two_step");
    return failed;
}
