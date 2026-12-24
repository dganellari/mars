#include "emu_pmg_common.h"

namespace
{
using Residual = void(D32*, D8*, D32*, D32*, D8*, D8*, DR*, DR*, DR*);
extern "C"
{
    Residual CI(masked_residual_p3), CI(masked_residual_p7);
    int64_t TH(masked_residual_p3)(), TH(masked_residual_p7)();
}

template<int P>
void check_residual(Residual* kernel, int64_t threads)
{
    using Mesh       = CellwiseMesh<P, Real>;
    constexpr int n3 = Mesh::n3;
    auto m           = Mesh::random(13, 4, 71 + P);
    auto y           = random_vector(m.E * n3, 90);
    for (size_t t = 0; t < y.size(); t += 13)
        y[t] = m.values[t];
    std::vector<int32_t> all(m.E);
    for (int e = 0; e < m.E; ++e)
        all[e] = e;
    for (auto list : {all, std::vector<int32_t>{8, 2, 12, 1, 9}, std::vector<int32_t>{0}, std::vector<int32_t>{}})
    {
        std::vector<Real> r(m.E * n3, -103.), ref = r;
        int fixed = 0, free = 0;
        for (int e : list)
        {
            for (int i = 0; i < n3; ++i)
            {
                const size_t t = size_t(e) * n3 + i;
                if ((m.dirichlet_mask(e) >> Mesh::bit(i)) & 1u)
                {
                    ref[t] = 0.;
                    ++fixed;
                }
                else
                {
                    ref[t] = m.values[t] + (-1.) * y[t];
                    ++free;
                }
            }
        }
        if (list == all && (!fixed || !free)) std::abort();
        D32 ids = desc(list), eo = desc(m.edge_of), vo = desc(m.vert_of);
        D8 fc = desc(m.face_code), edges = desc(m.edge_dir), verts = desc(m.vert_dir);
        DR b = desc(m.values), ax = desc(y), out = desc(r);
        emulate(threads, list.size(), [&] { kernel(&ids, &fc, &eo, &vo, &edges, &verts, &b, &ax, &out); });
        report("masked b - Ax", P, differ(r, ref), r.size());
    }
}
} // namespace
int main()
{
    check_residual<3>(CI(masked_residual_p3), TH(masked_residual_p3)());
    check_residual<7>(CI(masked_residual_p7), TH(masked_residual_p7)());
    if (!failed) std::puts("PASS generated pmg_residual");
    return failed;
}
