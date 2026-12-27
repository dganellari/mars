#pragma once

#include <cmath>
#include <mpi.h>
#include <stdexcept>
#include <type_traits>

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

namespace detail
{
// The nodal steppers have the same velocity and pressure layout. Keep their
// setup, face history and operator policy out of the mixed-space driver.
template<class Stepper, class Real>
class NodalProjection
{
    Stepper& s;
    Real dt, nu, rho;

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
    }

public:
    template<class Kernel, class... Options>
    NodalProjection(Stepper& stepper, Real time_step, Real viscosity, Real density, Kernel kernel, Options... options)
        : s(stepper), dt(time_step), nu(viscosity), rho(density)
    {
        if (!(dt > 0 && nu >= 0 && rho > 0 && std::isfinite(dt) && std::isfinite(nu) && std::isfinite(rho)))
            throw std::invalid_argument("Invalid flow time step, kinematic viscosity or density");
        setupNSStepper(s, nu, dt, kernel, options...);
    }

    void start()
    {
        applyInitialCondition(s);
        seedFlux();
    }

    // For a prescribed initial field, set owned values including walls first.
    void startFromFields()
    {
        s.domain.exchangeNodeHalo(s.d_u);
        s.domain.exchangeNodeHalo(s.d_v);
        s.domain.exchangeNodeHalo(s.d_w);
        s.domain.exchangeNodeHalo(s.d_p);
        seedFlux();
    }

    bool step()
    {
        ProjectionOperators ops;
        return step(ops);
    }

    template<class Operators>
    bool step(Operators& ops)
    {
        runNsStep(s, dt, nu, rho, ops);
        int failed = s.lastPressureIters == -2 || s.lastUIters == -2 || s.lastVIters == -2 || s.lastWIters == -2;
        if (MPI_Allreduce(MPI_IN_PLACE, &failed, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD) != MPI_SUCCESS)
            throw std::runtime_error("Cannot check projection status");
        return !failed;
    }
};
} // namespace detail

// A configured stepper can supply the time step directly. Existing nodal
// callers still pass the physical parameters and choose the kernel at setup.
template<class Stepper, class Real = void>
class ProjectionFlow
{
    Stepper& s;
    using Driver = std::conditional_t<std::is_void_v<Real>, Stepper&, detail::NodalProjection<Stepper, Real>>;
    Driver driver;
    enum class State
    {
        Ready,
        Running,
        Failed
    };
    State state = State::Ready;

    void begin()
    {
        if (state != State::Ready) throw std::logic_error("Flow has already started");
        // An exception must not leave a partially initialized flow usable.
        state = State::Failed;
    }

public:
    template<class... Options>
    explicit ProjectionFlow(Stepper& stepper, Options... options)
        : s(stepper)
        , driver(stepper, options...)
    {
    }

    ProjectionFlow(const ProjectionFlow&)            = delete;
    ProjectionFlow& operator=(const ProjectionFlow&) = delete;

    void start()
    {
        begin();
        driver.start();
        state = State::Running;
    }

    void startFromFields()
    {
        begin();
        driver.startFromFields();
        state = State::Running;
    }

    // Restore the complete stepper state, including any flux and time history.
    // Repeating the initial projection would change a saved solution.
    template<class Restore>
    void resume(Restore restore)
    {
        begin();
        int valid = restore(s) ? 1 : 0;
        if (MPI_Allreduce(MPI_IN_PLACE, &valid, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD) != MPI_SUCCESS || !valid)
            throw std::runtime_error("Incomplete flow checkpoint");
        state = State::Running;
    }

    template<class... Operators>
    bool step(Operators&... ops)
    {
        if (state != State::Running) throw std::logic_error("Flow needs a valid initial or restored state");
        state = State::Failed;
        // The driver reports a collective outcome. GMRES already makes its
        // stopping decision on a global residual, so it needs no extra reduction.
        if (!driver.step(ops...)) return false;
        state = State::Running;
        return true;
    }
};

template<class Stepper, class Real, class Kernel, class... Options>
ProjectionFlow(Stepper&, Real, Real, Real, Kernel, Options...) -> ProjectionFlow<Stepper, Real>;
} // namespace mars::fem
