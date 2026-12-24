#pragma once

#include "mars_marsir_ptx_cellwise.hpp"
#include "backend/distributed/unstructured/solvers/mars_cellwise_h_coarse.hpp"

namespace mars::marsir
{

class HLevelPtx : public CellwisePtx, public cellwise::h_coarse::Kernels
{
    using Level = cellwise::h_coarse::Level;
    CUfunction mat_, restrict_, prolong_, add_, mask_, cheb_[3];
    thrust::device_vector<double> weights_;

public:
    long long matrices = 0, restrictions = 0, prolongations = 0, residuals = 0, smoothers = 0;
    explicit HLevelPtx(const std::string& dir)
        : CellwisePtx(dir + "/h_levels_sm90.ptx", 1)
        , mat_(function("h_apply"))
        , restrict_(function("h_restrict"))
        , prolong_(function("h_prolong"))
        , add_(function("h_prolong_add"))
        , mask_(function("masked_residual_p1"))
        , cheb_{function("cheb_first0_p1"), function("cheb_first_p1"), function("cheb_next_p1")}
    {
        std::vector<double> w(512);
        for (int child = 0; child < 8; ++child)
            for (int i = 0; i < 8; ++i)
                for (int j = 0; j < 8; ++j)
                    w[(child * 8 + i) * 8 + j] = cellwise::h_coarse::weight(child, i, j);
        weights_.assign(w.begin(), w.end());
        MARS_CELLWISE_CK(cudaDeviceSynchronize());
    }
    void matrix(const Level& level, const double* in, double* out, cudaStream_t s) override
    {
        ++matrices;
        const long long n = level.grid.elements() * 8;
        std::vector<Arg> a{vec(level.matrix), {in, n}, {out, n}};
        launch(mat_, a, (n + 31) / 32, s);
    }
    void transfer(const Level& level, bool transpose, bool add, const double* in, double* out, cudaStream_t s) override
    {
        const long long coarse = level.grid.elements(), fine = coarse * 8;
        const long long m = transpose ? coarse : fine;
        if (transpose)
            ++restrictions;
        else
            ++prolongations;
        std::vector<Arg> a{vec(level.children), vec(weights_), {in, transpose ? fine : coarse}, {out, m}};
        launch(transpose ? restrict_ : (add ? add_ : prolong_), a, (m + 31) / 32, s);
    }
    void residual(const Level& level, const double* b, const double* y, double* r, cudaStream_t s) override
    {
        ++residuals;
        const auto& t     = *level.tables;
        const long long n = t.local * 8;
        std::vector<Arg> a{
            vec(level.element_ids), vec(t.face_code), vec(t.edge_of), vec(t.vert_of), vec(t.edge_dirichlet),
            vec(t.vert_dirichlet),  {b, n},           {y, n},         {r, n}};
        launch(mask_, a, t.local, s);
    }
    void smooth(Level& level,
                int kind,
                const double* b,
                const double* y,
                const double* ghost,
                double* x,
                double c1,
                double c2,
                const cellwise::ElementList& set,
                cudaStream_t s) override
    {
        if (!set.count) return;
        ++smoothers;
        const auto& t     = *level.tables;
        const long long n = t.local * 8;
        const cellwise::ElementList ids{set.ids ? set.ids : thrust::raw_pointer_cast(level.element_ids.data()),
                                        set.count};
        auto a = topology_args(b, ghost, t, ids, 8);
        a.insert(a.begin() + 2, Arg{y ? y : b, n});
        a.push_back(vec(t.counting));
        a.push_back(vec(t.edge_dirichlet));
        a.push_back(vec(t.vert_dirichlet));
        a.push_back(vec(level.diagonal));
        a.push_back(vec(level.direction));
        a.push_back({x, n});
        launch(cheb_[kind], a, set.count, s, {}, {c1, c2});
    }
};
} // namespace mars::marsir
