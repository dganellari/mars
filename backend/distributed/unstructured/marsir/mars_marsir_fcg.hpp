#pragma once

#include "mars_marsir_ptx_cellwise.hpp"
#include "backend/distributed/unstructured/solvers/mars_cellwise_fcg.hpp"

namespace mars::marsir
{

class FcgPtx : public CellwisePtx, public cellwise::FcgStages
{
    using Step                 = cellwise::fcg_detail::Step;
    static constexpr int slots = cellwise::fcg_detail::kCount;
    long long local_, n_;
    thrust::device_vector<double> partial_;
    int blocks_;
    CUfunction pair_, dots_, update_, direction_, fold_[2], totals_[2], finish_[3], steps_[3];

    int fold(int nv, double* dst, cudaStream_t stream)
    {
        std::vector<Arg> args{{thrust::raw_pointer_cast(partial_.data()), local_ * nv}, {dst, blocks_ * nv}};
        launch(fold_[nv - 1], args, blocks_, stream, {local_});
        return blocks_;
    }
    Arg all() { return element_list({nullptr, local_}, local_); }

public:
    long long calls = 0;
    FcgPtx(const std::string& dir, int p, long long local)
        : CellwisePtx(dir + "/fcg_p" + std::to_string(p) + "_sm90.ptx", p)
        , local_(local)
        , n_(local * n3())
        , partial_(2 * local)
    {
        auto name  = [p](const char* op) { return std::string("fcg_") + op + "_p" + std::to_string(p); };
        pair_      = function(name("pair"));
        dots_      = function(name("dots"));
        update_    = function(name("update"));
        direction_ = function(name("direction"));
        for (int i = 0; i < 2; ++i)
        {
            fold_[i]   = function("fold_nv" + std::to_string(i + 1));
            totals_[i] = function("totals_nv" + std::to_string(i + 1));
        }
        const char* names[] = {"start", "qp", "next"};
        for (int i = 0; i < 3; ++i)
        {
            finish_[i] = function(std::string("finish_") + names[i]);
            steps_[i]  = function(std::string("step_") + names[i]);
        }
        int device, sms;
        MARS_CELLWISE_CK(cudaGetDevice(&device));
        MARS_CELLWISE_CK(cudaDeviceGetAttribute(&sms, cudaDevAttrMultiProcessorCount, device));
        blocks_ = 2 * sms;
    }
    int pair(const double* q, const double* p, double* out, cudaStream_t s) override
    {
        ++calls;
        if (local_)
        {
            std::vector<Arg> a{all(), {q, n_}, {p, n_}, {nullptr, 0}, vec(partial_)};
            launch(pair_, a, local_, s);
        }
        return fold(1, out, s);
    }
    int dots(const double* r, const double* q, const double* z, double* out, cudaStream_t s) override
    {
        ++calls;
        if (local_)
        {
            std::vector<Arg> a{all(), {r, n_}, {q, n_}, {z, n_}, {nullptr, 0}, vec(partial_)};
            launch(dots_, a, local_, s);
        }
        return fold(2, out, s);
    }
    void update(double* x, double* r, const double* p, const double* q, const double* sc, cudaStream_t s) override
    {
        ++calls;
        if (!local_) return;
        std::vector<Arg> a{all(), {x, n_}, {r, n_}, {p, n_}, {q, n_}, {sc, slots}};
        launch(update_, a, local_, s);
    }
    void direction(double* p, const double* z, const double* sc, cudaStream_t s) override
    {
        ++calls;
        if (!local_) return;
        std::vector<Arg> a{all(), {p, n_}, {z, n_}, {sc, slots}};
        launch(direction_, a, local_, s);
    }
    void finish(Step step, int nv, bool global, const double* partial, int blocks, double* sc, cudaStream_t s) override
    {
        ++calls;
        std::vector<Arg> a{{partial, blocks * nv}, {sc, slots}};
        launch(global ? finish_[step] : totals_[nv - 1], a, 1, s, {blocks});
    }
    void step(Step step, double* sc, cudaStream_t s) override
    {
        ++calls;
        std::vector<Arg> a{{sc, slots}};
        launch(steps_[step], a, 1, s);
    }
};
} // namespace mars::marsir
