#pragma once
#include "coarse.hpp"
#include "fine.hpp"

namespace tet_solve
{
inline void invert_free_diagonal(Array<double>& diagonal)
{
    auto d = ptr(diagonal);
    each(
        diagonal.size(), TET_FOR(int i) {
            if (d[i] > 0.) d[i] = 1. / d[i];
        });
}

class Cycle
{
    int n, elements;
    FineApply& fine;
    Gather& sum3;
    Gather sum1;
    Coarse coarse;
    double weight[2];
    Array<double> residual, assembled, inv, p, restricted, coarse_sum, coarse_owned, correction;
    Array<int> slots;

public:
    void difference(const double* rhs, const double* x)
    {
        fine.apply(x, ptr(residual));
        auto r        = ptr(residual);
        auto diagonal = ptr(inv);
        each(n, TET_FOR(int i) { r[i] = diagonal[i] ? rhs[i] - r[i] : 0.; });
    }
    void smooth(const double* rhs, double* x, double w)
    {
        difference(rhs, x);
        sum3.sum(ptr(residual), ptr(assembled));
        auto a = ptr(assembled);
        auto d = ptr(inv);
        each(n, TET_FOR(int i) { x[i] += w * d[i] * a[i]; });
    }

    Cycle(const Mesh& m, const std::string& dir, FineApply& op, Gather& dss)
        : n(20 * m.owned)
        , elements(m.owned)
        , fine(op)
        , sum3(dss)
        , sum1(m, 1, dir)
        , coarse(m)
        , residual(n)
        , assembled(n)
        , inv(n)
        , p(m.transfer)
        , restricted(4 * elements)
        , coarse_sum(restricted.size())
        , coarse_owned(m.rows)
        , correction(m.rows)
        , slots(m.owner_slot)
    {
        Array<double> diagonal(m.diagonal);
        sum3.sum(ptr(diagonal), ptr(inv));
        invert_free_diagonal(inv);
        // Gershgorin on the assembled Jacobi-scaled operator, bounded by the worst element row.
        double high;
        MPI_Allreduce(&m.lambda_max, &high, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
        double low = high / 8., mid = (low + high) / 2., delta = (high - low) / (2. * std::sqrt(2.));
        weight[0] = 1. / (mid + delta);
        weight[1] = 1. / (mid - delta);
    }
    void apply(const double* rhs, double* x)
    {
        each(n, TET_FOR(int i) { x[i] = 0.; });
        smooth(rhs, x, weight[0]);
        smooth(rhs, x, weight[1]);
        difference(rhs, x);
        auto P = ptr(p);
        auto r = ptr(residual);
        auto c = ptr(restricted);
        each(
            4 * elements, TET_FOR(int k) {
                int e = k / 4, j = k % 4;
                double v = 0.;
                for (int i = 0; i < 20; ++i)
                    v += P[4 * i + j] * r[20 * e + i];
                c[k] = v;
            });
        sum1.sum(c, ptr(coarse_sum));
        auto gathered = ptr(coarse_sum);
        auto owner    = ptr(slots);
        auto b        = ptr(coarse_owned);
        each(slots.size(), TET_FOR(int i) { b[i] = gathered[owner[i]]; });
        coarse.apply(b, ptr(correction));
        // Seed a single copy per interior coarse vertex; DSS broadcasts its correction.
        auto z = ptr(correction);
        each(4 * elements, TET_FOR(int i) { c[i] = 0.; });
        each(slots.size(), TET_FOR(int i) { c[owner[i]] = z[i]; });
        sum1.sum(c, gathered);
        each(
            n, TET_FOR(int k) {
                int e = k / 20, i = k % 20;
                double v = 0.;
                for (int j = 0; j < 4; ++j)
                    v += P[4 * i + j] * gathered[4 * e + j];
                x[k] += v;
            });
        smooth(rhs, x, weight[1]);
        smooth(rhs, x, weight[0]);
    }
};
} // namespace tet_solve
