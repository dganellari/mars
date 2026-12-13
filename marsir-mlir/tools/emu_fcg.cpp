#include "emu_bp_stage.h"

#define JOIN_I(a, b) a##b
#define JOIN(a, b) JOIN_I(a, b)
#define K(name) JOIN(_mlir_ciface_fcg_##name##_p, MIR_DSS_P)
using D = Desc<double>;
using I = Desc<int32_t>;
extern "C"
{
    void K(pair)(I*, D*, D*, D*, D*);
    void K(dots)(I*, D*, D*, D*, D*, D*);
    void K(direction)(I*, D*, D*, D*);
    void K(update)(I*, D*, D*, D*, D*, D*);
    void _mlir_ciface_fold_nv1(D*, D*, int64_t);
    void _mlir_ciface_fold_nv2(D*, D*, int64_t);
    void _mlir_ciface_totals_nv1(D*, D*, int64_t);
    void _mlir_ciface_totals_nv2(D*, D*, int64_t);
    void _mlir_ciface_finish_start(D*, D*, int64_t);
    void _mlir_ciface_finish_qp(D*, D*, int64_t);
    void _mlir_ciface_finish_next(D*, D*, int64_t);
    void _mlir_ciface_step_start(D*);
    void _mlir_ciface_step_qp(D*);
    void _mlir_ciface_step_next(D*);
}

int main()
{
    constexpr int n = MIR_DSS_P + 1, copies = n * n * n, elements = 4;
    std::vector<int32_t> ids{2, 0, 3};
    const int count = ids.size();
    std::vector<double> x(elements * copies), r(x.size()), p(x.size()), q(x.size()), z(x.size());
    for (size_t i = 0; i < x.size(); ++i)
    {
        x[i] = 1;
        r[i] = int(i % 11) - 5;
        p[i] = int(i % 3) + 1;
        q[i] = 2 * p[i];
        z[i] = r[i] * 0.5;
    }
    auto xref = x, rref = r, pref = p;
    std::vector<double> sc(6), distributed(6), part(2 * count), reduced(4);
    auto id = descriptor(ids);
    auto dx = descriptor(x), dr = descriptor(r), dp = descriptor(p), dq = descriptor(q), dz = descriptor(z);
    auto ds = descriptor(sc), dd = descriptor(distributed), da = descriptor(part), db = descriptor(reduced);
    double rz = 0, qz = 0, qp = 0;
    for (auto e : ids)
        for (int l = 0; l < copies; ++l)
        {
            int i = e * copies + l;
            rz += r[i] * z[i];
            qz += q[i] * z[i];
            qp += q[i] * p[i];
        }
    blocks(32, count, [&] { K(dots)(&id, &dr, &dq, &dz, &ds, &da); });
    blocks(32, 2, [&] { _mlir_ciface_fold_nv2(&da, &db, count); });
    blocks(32, 1, [&] { _mlir_ciface_finish_start(&db, &ds, 2); });
    blocks(32, 1, [&] { _mlir_ciface_totals_nv2(&db, &dd, 2); });
    equal(distributed[4], rz, "local rz");
    equal(distributed[5], qz, "local qz");
    blocks(32, 1, [&] { _mlir_ciface_step_start(&dd); });
    equal(sc[0], rz, "start");
    equal(sc[3], rz, "initial rz");
    equal(sc[2], 0, "initial beta");
    blocks(32, count, [&] { K(pair)(&id, &dq, &dp, &ds, &da); });
    db.sizes[0] = 2; // One output per block for the single dot product.
    blocks(32, 2, [&] { _mlir_ciface_fold_nv1(&da, &db, count); });
    blocks(32, 1, [&] { _mlir_ciface_finish_qp(&db, &ds, 2); });
    blocks(32, 1, [&] { _mlir_ciface_totals_nv1(&db, &dd, 2); });
    blocks(32, 1, [&] { _mlir_ciface_step_qp(&dd); });
    equal(sc[1], qp, "qp");
    equal(distributed[1], qp, "split qp");
    blocks(32, count, [&] { K(update)(&id, &dx, &dr, &dp, &dq, &ds); });
    double next_rz = 0;
    for (auto e : ids)
        for (int l = 0; l < copies; ++l)
        {
            int i = e * copies + l;
            xref[i] += (rz / qp) * p[i];
            rref[i] -= (rz / qp) * q[i];
            next_rz += rref[i] * z[i];
        }
    for (size_t i = 0; i < x.size(); ++i)
    {
        equal(x[i], xref[i], "x");
        equal(r[i], rref[i], "r");
    }
    // Synthetic MPI totals check the scalar recurrence independently of summation order.
    reduced = {next_rz, qz, 0, 0};
    db      = descriptor(reduced);
    blocks(32, 1, [&] { _mlir_ciface_finish_next(&db, &ds, 2); });
    blocks(32, 1, [&] { _mlir_ciface_totals_nv2(&db, &dd, 2); });
    blocks(32, 1, [&] { _mlir_ciface_step_next(&dd); });
    for (int i = 0; i < 4; ++i)
        equal(distributed[i], sc[i], "single and split reductions");
    equal(sc[0], next_rz, "new rz");
    equal(sc[2], -qz / qp, "flexible beta");
    blocks(32, count, [&] { K(direction)(&id, &dp, &dz, &ds); });
    for (auto e : ids)
        for (int l = 0; l < copies; ++l)
        {
            int i   = e * copies + l;
            pref[i] = z[i] + (-qz / qp) * pref[i];
        }
    for (size_t i = 0; i < p.size(); ++i)
        equal(p[i], pref[i], "direction");
    puts("PASS generated FCG dot products, reductions, flexible beta, x/r and direction");
}
