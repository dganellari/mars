#include "backend/distributed/unstructured/fem/mars_projection_flow.hpp"
#include <iostream>

// Exercise the collective startup and error paths without requiring a GPU.
namespace
{
struct Fields
{
    struct Halo
    {
        int calls = 0;
        void exchangeNodeHalo(int& value) { ++calls; ++value; }
    } domain;
    int d_u = 0, d_v = 0, d_w = 0, d_p = 0;
    int lastPressureIters = 0, lastUIters = 0, lastVIters = 0, lastWIters = 0;
    int history = 0;
};

struct LegacyTransport : Fields
{
    bool useFaceFlux = true;
    int flux = 0;
};

struct Transport : LegacyTransport {};

void check(bool pass)
{
    if (!pass) throw std::runtime_error("Flow contract failed");
}

void setupNSStepper(Fields&, double nu, double dt, int kernel)
{
    check(nu == .1 && dt == .02 && kernel == 3);
}

void applyInitialCondition(Fields& s) { s.d_u = 4; }
void applyInitialCondition(Transport& s)
{
    s.d_u = 8;
    s.domain.exchangeNodeHalo(s.d_u);
    s.domain.exchangeNodeHalo(s.d_v);
    s.domain.exchangeNodeHalo(s.d_w);
    s.domain.exchangeNodeHalo(s.d_p);
}
void initFaceFluxFromSyncedVelocity(Transport& s) { s.flux = s.d_u; }
void initFaceFluxFromVelocity(LegacyTransport& s)
{
    s.domain.exchangeNodeHalo(s.d_u);
    s.domain.exchangeNodeHalo(s.d_v);
    s.domain.exchangeNodeHalo(s.d_w);
    s.flux = s.d_u;
}

void runNsStep(Fields& s, double dt, double nu, double rho, mars::fem::ProjectionOperators&)
{
    check(dt == .02 && nu == .1 && rho == 2.);
    ++s.history;
}

template<class F>
void rejected(F f)
{
    try { f(); }
    catch (const std::logic_error&) { return; }
    check(false);
}
} // namespace

int main(int argc, char** argv)
{
    MPI_Init(&argc, &argv);
    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    try
    {
        using mars::fem::ProjectionFlow;
        Fields basic;
        rejected([&] { ProjectionFlow f(basic, 0., .1, 2., 3); });
        ProjectionFlow cavity(basic, .02, .1, 2., 3);
        rejected([&] { cavity.step(); });
        cavity.start();
        check(basic.d_u == 4 && cavity.step());
        rejected([&] { cavity.start(); });

        LegacyTransport legacy;
        ProjectionFlow fallback(legacy, .02, .1, 2., 3);
        fallback.start();
        check(legacy.domain.calls == 3 && legacy.flux == 5);

        Transport initial;
        ProjectionFlow initialized(initial, .02, .1, 2., 3);
        initialized.start();
        check(initial.domain.calls == 4 && initial.flux == 9);

        Transport disabled;
        disabled.useFaceFlux = false;
        ProjectionFlow no_flux(disabled, .02, .1, 2., 3);
        no_flux.startFromFields();
        check(disabled.domain.calls == 4 && disabled.flux == 0);

        Transport t;
        ProjectionFlow flow(t, .02, .1, 2., 3);
        t.d_u = 8;
        flow.startFromFields();
        check(t.domain.calls == 4 && t.flux == 9 && t.d_v == 1 && t.d_w == 1 && t.d_p == 1);
        if (!rank) t.lastVIters = -2;
        check(!flow.step());
        rejected([&] { flow.step(); });

        Transport saved;
        ProjectionFlow restart(saved, .02, .1, 2., 3);
        restart.resume([](Transport& s) {
            s.flux = 17;
            s.history = 4;
            return true;
        });
        check(restart.step() && saved.flux == 17 && saved.history == 5);

        Transport partial;
        ProjectionFlow incomplete(partial, .02, .1, 2., 3);
        bool failed = false;
        try { incomplete.resume([rank](Transport&) { return rank != 0; }); }
        catch (const std::runtime_error&) { failed = true; }
        check(failed);
        rejected([&] { incomplete.step(); });
        if (!rank) std::cout << "PASS: projection flow lifecycle\n";
    }
    catch (const std::exception& e)
    {
        std::cerr << e.what() << '\n';
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    MPI_Finalize();
}
