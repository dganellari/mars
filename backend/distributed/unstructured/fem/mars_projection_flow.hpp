#pragma once

#include <cmath>
#include <mpi.h>
#include <stdexcept>

namespace mars::fem
{
// Override individual operations in a derived policy. The driver passes the
// concrete policy through the step, so the GPU launch sites need no virtual calls.
struct ProjectionOperators
{
    template<class S, class R>
    void predict(S& s, R dt, R rho) const { runPredictorStep(s, dt, rho); }

    template<class S, class R>
    void diffuse(S& s, R dt) const { runImplicitDiffusionStep(s, dt); }

    template<class S, class R, class... Iterate>
    void pressure(S& s, R dt, R rho, Iterate... iterate) const
    {
        runPressureSolveStep(s, dt, rho, iterate...);
    }

    template<class S, class Correct>
    void correct(S& s, Correct& component, bool inPlace) const
    {
        component(s.d_u, inPlace ? s.d_u : s.d_uStarStar, s.d_gradPhix, s.d_uTarget);
        component(s.d_v, inPlace ? s.d_v : s.d_vStarStar, s.d_gradPhiy, s.d_vTarget);
        component(s.d_w, inPlace ? s.d_w : s.d_wStarStar, s.d_gradPhiz, s.d_wTarget);
    }

    template<class S, class R>
    void correctFlux(S& s, R scale) const { runFaceCorrection(s, scale); }

    template<class S>
    void fluxBalance(S& s) const { measureFaceBalance(s); }

    template<class S, class R>
    void continuity(S& s, R dt, R rho) const { measureVelocityDivergence(s, dt, rho); }
};

// The configured stepper owns all fields. Like NavierStokes, this fixed-step
// driver starts once and reports a failed step on every rank.
template<class Stepper, class Real>
class ProjectionFlow
{
    Stepper& s;
    Real dt, nu, rho;
    enum class State { Ready, Running, Failed };
    State state = State::Ready;

    void requireReady() const
    {
        if (state != State::Ready) throw std::logic_error("Flow has already started");
    }

    void seedFlux()
    {
        if constexpr (requires { initFaceFluxFromSyncedVelocity(s); })
        {
            if (s.useFaceFlux) initFaceFluxFromSyncedVelocity(s);
        }
        else if constexpr (requires { initFaceFluxFromVelocity(s); })
        {
            if (s.useFaceFlux) initFaceFluxFromVelocity(s);
        }
        state = State::Running;
    }

public:
    template<class Kernel, class... Options>
    ProjectionFlow(Stepper& stepper, Real time_step, Real viscosity, Real density, Kernel kernel, Options... options)
        : s(stepper), dt(time_step), nu(viscosity), rho(density)
    {
        if (!(dt > 0 && nu >= 0 && rho > 0 && std::isfinite(dt) && std::isfinite(nu) && std::isfinite(rho)))
            throw std::invalid_argument("Invalid flow time step, kinematic viscosity or density");
        setupNSStepper(s, nu, dt, kernel, options...);
    }

    ProjectionFlow(const ProjectionFlow&) = delete;
    ProjectionFlow& operator=(const ProjectionFlow&) = delete;

    void start()
    {
        requireReady();
        applyInitialCondition(s);
        seedFlux();
    }

    // For a prescribed initial field, set owned values including walls first.
    void startFromFields()
    {
        requireReady();
        s.domain.exchangeNodeHalo(s.d_u);
        s.domain.exchangeNodeHalo(s.d_v);
        s.domain.exchangeNodeHalo(s.d_w);
        s.domain.exchangeNodeHalo(s.d_p);
        seedFlux();
    }

    // Restore the full checkpoint after setup. Recomputing flux from velocity
    // here would lose the last pressure correction. Keep the BDF history too.
    template<class Restore>
    void resume(Restore restore)
    {
        requireReady();
        int valid = restore(s) ? 1 : 0;
        MPI_Allreduce(MPI_IN_PLACE, &valid, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
        if (!valid)
        {
            state = State::Failed;
            throw std::runtime_error("Incomplete flow checkpoint");
        }
        state = State::Running;
    }

    bool step()
    {
        ProjectionOperators ops;
        return step(ops);
    }

    template<class Operators>
    bool step(Operators& ops)
    {
        if (state != State::Running) throw std::logic_error("Flow needs a valid initial or restored state");
        runNsStep(s, dt, nu, rho, ops);
        int failed = s.lastPressureIters == -2 || s.lastUIters == -2 || s.lastVIters == -2 || s.lastWIters == -2;
        MPI_Allreduce(MPI_IN_PLACE, &failed, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
        if (failed) state = State::Failed;
        return !failed;
    }
};
} // namespace mars::fem
