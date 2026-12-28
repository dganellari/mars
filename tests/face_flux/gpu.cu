#include "backend/distributed/unstructured/fem/mars_ns_pump_solver.hpp"

#include "backend/distributed/unstructured/fem/mars_projection_flow.hpp"

#ifndef MARS_ENABLE_HYPRE
#error "Face flux checks require a GPU Hypre build of MARS"
#endif

// The face-flux projection (useFaceFlux) on public Tet4 and Hex8 boxes, inflow at x0 (Uinf along +x),
// a do-nothing pressure outlet at x1, no-slip walls; Hypre, divT gradient. The first pressure solve
// runs the operator self-check, which covers the outlet rows (the corrector's own gradient on the
// outlets' boundary faces) and aborts on a mismatch.
//   {tet,hex}_{ddt,k}_{scs,source}
//            assembled DDT or K; the openings' flux through the SCS term (useOpeningFluxSource =
//            false: where the outlet flux used to enter twice on DDT, and the inlet's not at all on K)
//            or the prescribed source (true, as ldp_fsi runs). Every step: the pressure solve
//            succeeds; each control volume balances (lastFaceFluxDivMax, the cached balance); and,
//            independently of it, the inflow and the outflow measured on the face flux itself (the
//            net interior flux out of the inlet plane's control volumes, and into the outlet
//            plane's) and on the solved velocity at the eligible outlets (u . A_b) all equal Uinf
//            times the inlet's area;
//   duct_{tet,hex}
//            a square duct driven by the pressure between two openings, with the convection on the
//            stored flux, run to steady state at 8 and 16 cells across: its flow rate against the exact
//            series (White). faceFluxBackflowBeta = 0 keeps the momentum entering upstream and converges;
//            1 (the default, for outlets) drops it and stays short at both meshes. With the Rhie-Chow
//            bracket (faceFluxRcScale 1): without it the tets' pressure decouples node by node;
//   duct_beta_node
//            the duct with a beta per node, 0 upstream and 1 downstream (where nothing enters), against
//            beta 0 everywhere: the same flow rate;
//   first_step_{tet,hex}
//            the first step's convection from a nonzero initial velocity: u = (1, a (x - x0), 0) has
//            u . grad v = a, so v falls at the rate a. With initFaceFluxFromVelocity it does; without
//            (F = 0, as setup leaves it) the first step convects nothing;
//   cavity_{tet,hex}
//            the Rhie-Chow bracket at prescribed velocities (faceFluxRcSmoothMode): a closed cavity at
//            rest, its lid too, with a linear pressure nothing balances. The exact answer is one
//            constant pressure. Without the walls' gradient in the smooth half (modes 1 and 2) F* is
//            -dt/rho grad p . A on every face, the walls' included, and one step removes the pressure to
//            the solve's tolerance; mode 0 leaves part of it;
//   the modes of the shared projection step (duct_forward, velocity_sweep, ...): see README.md;
//   failed   a deliberately failed pressure solve returns -2, and the convergence check rejects it;
//   reject   K with the legacy gradient, CG, MARS_HYPRE_USE_DDT, the face-flux convection without
//            implicit advection, a beta per node of the wrong size or missing on one rank, and no
//            outlet without a pin: std::invalid_argument on every rank, nothing changed.

using Key  = uint64_t;
using Real = double;

void require(bool pass, const char* message)
{
    int bad = pass ? 0 : 1, global = 0;
    MPI_Allreduce(&bad, &global, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if (global) throw std::runtime_error(message);
}
template<class T>
std::vector<T> host(const cstone::DeviceVector<T>& d)
{
    std::vector<T> h(d.size());
    if (!h.empty()) cudaCheckCall(cudaMemcpy(h.data(), d.data(), h.size() * sizeof(T), cudaMemcpyDeviceToHost));
    return h;
}
template<class T>
void upload(const std::vector<T>& h, cstone::DeviceVector<T>& d)
{
    d.resize(h.size());
    if (!h.empty()) cudaCheckCall(cudaMemcpy(d.data(), h.data(), h.size() * sizeof(T), cudaMemcpyHostToDevice));
}

// The box [x0, x0 + 1] x [y0, y0 + ly] x [z0, z0 + lz] of cells^3 bricks: five tets each (the
// tests/outlet_pressure pattern) or one hex with warped interior nodes; elements dealt round-robin.
struct Box
{
    static constexpr double x0 = 0.123456789, y0 = .234567891, z0 = .345678912;
    int cells;
    double ly, lz;
    bool square = false;
    explicit Box(int cells_, double ly_ = .7, double lz_ = .6) : cells(cells_), ly(ly_), lz(lz_) {}
    std::array<double, 3> point(int x, int y, int z, bool warp) const
    {
        const bool interior = warp && !square && x > 0 && x < cells && y > 0 && y < cells && z > 0 && z < cells;
        const double h      = 1. / cells;
        const double wx = interior ? .12 * h * std::sin(2.1 * x + 1.3 * y + .7 * z) : 0,
                     wy = interior ? .12 * h * std::cos(1.7 * x - .9 * y + 1.1 * z) : 0,
                     wz = interior ? .12 * h * std::sin(.8 * x + 1.9 * y - 1.4 * z) : 0;
        return {x0 + x * h + wx, y0 + (square ? 1. : ly) * (y * h + wy), z0 + (square ? 1. : lz) * (z * h + wz)};
    }
    Key index(int x, int y, int z) const { return Key(x + (cells + 1) * (y + (cells + 1) * z)); }
};
double determinant(std::array<double, 3> a, std::array<double, 3> b, std::array<double, 3> c, std::array<double, 3> d)
{
    for (int k = 0; k < 3; ++k)
    {
        b[k] -= a[k];
        c[k] -= a[k];
        d[k] -= a[k];
    }
    return b[0] * (c[1] * d[2] - c[2] * d[1]) - b[1] * (c[0] * d[2] - c[2] * d[0]) + b[2] * (c[0] * d[1] - c[1] * d[0]);
}
template<class Tag>
std::unique_ptr<mars::ElementDomain<Tag, Real, Key, cstone::execution::Gpu>> make_domain(const Box& box, int rank, int ranks)
{
    using Domain   = mars::ElementDomain<Tag, Real, Key, cstone::execution::Gpu>;
    constexpr bool hex = std::is_same_v<Tag, mars::HexTag>;
    typename Domain::HostCoordsTuple xyz;
    typename Domain::HostConnectivityTuple conn;
    const int n = box.cells;
    std::vector<std::array<double, 3>> points;
    for (int z = 0; z <= n; ++z)
        for (int y = 0; y <= n; ++y)
            for (int x = 0; x <= n; ++x)
            {
                points.push_back(box.point(x, y, z, hex));
                std::get<0>(xyz).push_back(points.back()[0]);
                std::get<1>(xyz).push_back(points.back()[1]);
                std::get<2>(xyz).push_back(points.back()[2]);
            }
    int element = 0;
    for (int z = 0; z < n; ++z)
        for (int y = 0; y < n; ++y)
            for (int x = 0; x < n; ++x)
            {
                if constexpr (hex)
                {
                    const Key c[8] = {box.index(x, y, z),         box.index(x + 1, y, z),
                                      box.index(x + 1, y + 1, z), box.index(x, y + 1, z),
                                      box.index(x, y, z + 1),     box.index(x + 1, y, z + 1),
                                      box.index(x + 1, y + 1, z + 1), box.index(x, y + 1, z + 1)};
                    if (element++ % ranks != rank) continue;
                    std::get<0>(conn).push_back(c[0]);
                    std::get<1>(conn).push_back(c[1]);
                    std::get<2>(conn).push_back(c[2]);
                    std::get<3>(conn).push_back(c[3]);
                    std::get<4>(conn).push_back(c[4]);
                    std::get<5>(conn).push_back(c[5]);
                    std::get<6>(conn).push_back(c[6]);
                    std::get<7>(conn).push_back(c[7]);
                }
                else
                {
                    const int pattern[5][4] = {{1, 2, 4, 7}, {0, 1, 2, 4}, {3, 1, 2, 7}, {5, 1, 4, 7}, {6, 2, 4, 7}};
                    for (auto& cell : pattern)
                    {
                        std::array<Key, 4> nodes;
                        for (int a = 0; a < 4; ++a)
                        {
                            const int c = cell[a] ^ ((x + y + z) & 1);
                            nodes[a]    = box.index(x + (c & 1), y + ((c >> 1) & 1), z + ((c >> 2) & 1));
                        }
                        if (determinant(points[nodes[0]], points[nodes[1]], points[nodes[2]], points[nodes[3]]) < 0)
                            std::swap(nodes[0], nodes[1]);
                        if (element++ % ranks != rank) continue;
                        std::get<0>(conn).push_back(nodes[0]);
                        std::get<1>(conn).push_back(nodes[1]);
                        std::get<2>(conn).push_back(nodes[2]);
                        std::get<3>(conn).push_back(nodes[3]);
                    }
                }
            }
    return std::make_unique<Domain>(xyz, conn, rank, ranks, 8, false, 1);
}

// Boundaries, and the openings' outward area per node (owner-complete): the rectangular dual of the
// face grid, a quarter cell per adjacent cell, so each opening's areas sum to its area. The plane x0
// is the inlet, or with pressure_driven a second pressure opening.
template<class Stepper, class Domain>
void openings(Stepper& s, const Domain& domain, const Box& box, bool outlet_area, bool slip_z = false,
              bool pressure_driven = false)
{
    // The domain rebuilds node coordinates from the SFC keys (quantized to ~1e-6): planes within 1e-5.
    const auto x = host(domain.getNodeX());
    const auto y = host(domain.getNodeY());
    const auto z = host(domain.getNodeZ());
    const double hy = box.ly / box.cells, hz = box.lz / box.cells, x1 = Box::x0 + 1;
    std::vector<double> ax(x.size(), 0), zero(x.size(), 0), bx(x.size(), 0);
    for (size_t i = 0; i < x.size(); ++i)
    {
        const int j = int(std::lround((y[i] - Box::y0) / hy)), k = int(std::lround((z[i] - Box::z0) / hz));
        const double w = (j == 0 || j == box.cells ? .5 : 1.) * (k == 0 || k == box.cells ? .5 : 1.) * hy * hz;
        const bool z_plane = std::abs(z[i] - Box::z0) < 1e-5 || std::abs(z[i] - (Box::z0 + box.lz)) < 1e-5;
        if (slip_z && z_plane) s.slipNodes[2].push_back(int(i));
        if (std::abs(x[i] - Box::x0) < 1e-5)
        {
            (pressure_driven ? s.outletNodes : s.inletNodes).push_back(int(i));
            (pressure_driven ? bx : ax)[i] = -w;
        }
        else if (std::abs(x[i] - x1) < 1e-5)
        {
            s.outletNodes.push_back(int(i));
            bx[i] = outlet_area ? w : 0;
        }
        else if (std::abs(y[i] - Box::y0) < 1e-5 || std::abs(y[i] - (Box::y0 + box.ly)) < 1e-5 ||
                 (!slip_z && z_plane))
            s.wallNodes.push_back(int(i));
    }
    upload(ax, s.d_inletAreaVecX);
    upload(zero, s.d_inletAreaVecY);
    upload(zero, s.d_inletAreaVecZ);
    upload(bx, s.d_outletAreaVecX);
    upload(zero, s.d_outletAreaVecY);
    upload(zero, s.d_outletAreaVecZ);
}

// The last pressure solve succeeded: solveOneComponent returns -2 on failure, else its iterations,
// below the cap. (The cap alone accepts -2.)
template<class Stepper>
bool pressure_solve_succeeded(const Stepper& s)
{
    return s.lastPressureIters >= 0 && s.lastPressureIters < s.maxIter;
}

// What a flow with the convection on the stored flux sets beyond the conservation boxes.
struct Regime
{
    bool convection    = false;  // implicit advection on the stored flux
    double beta        = 1;      // faceFluxBackflowBeta
    double pressure    = 0;      // not 0: no inlet, this pressure at the plane x0 and 0 at x1
    double nu = .01, dt = .001;
};

template<class Tag>
struct Case
{
    using Domain  = mars::ElementDomain<Tag, Real, Key, cstone::execution::Gpu>;
    using Stepper = NSStepper<Key, Real, Tag>;
    Box box;
    std::shared_ptr<Domain> domain;
    std::unique_ptr<Stepper> s;
    using Flow = mars::fem::ProjectionFlow<Stepper, Real>;
    std::unique_ptr<Flow> flow;
    // shared: another case's mesh, to compare the face fluxes (on several ranks two meshes order their elements differently).
    Case(int rank, int ranks, PressureSolveKind solve, bool source, bool outlet_area = true, Box box_ = Box(6),
         Regime regime = Regime(), std::shared_ptr<Domain> shared = nullptr)
        : box(box_), domain(shared)
    {
        if (!domain) domain  = make_domain<Tag>(box, rank, ranks);
        s                    = std::make_unique<Stepper>(*domain, SolverKind::Hypre, 256, 2000, 1e-10, rank, ranks);
        s->Uinf              = 1;
        s->uinfBase          = 1;
        s->pumpZeroIC        = true;
        s->bcKind            = Stepper::BCKind::Pump;
        s->pressureSolve     = solve;
        s->useLegacyGradient = false;
        s->outletDoNothing   = true;
        s->useDirichletLift  = true;
        s->useOpeningFluxSource = source;
        s->useFaceFlux       = true;
        s->implicitAdvection    = regime.convection;
        s->faceFluxConvection   = regime.convection;
        s->faceFluxBackflowBeta = regime.beta;
        openings(*s, *domain, box, outlet_area, /*slip_z=*/false, regime.pressure != 0);
        flow = std::make_unique<Flow>(*s, regime.dt, regime.nu, 1., CvfemKernelVariant::Tensor);
        if (regime.pressure != 0) prescribe_pressure(regime.pressure);
    }
    // The openings' pressures: p at the plane x0, 0 at x1.
    void prescribe_pressure(double p)
    {
        const auto own  = host(s->ownershipMap());
        const auto n2d  = host(s->d_node_to_dof);
        const auto mask = host(s->d_isPressureBdryDof);
        const auto x    = host(domain->getNodeX());
        std::vector<double> target(s->numOwnedDofs, 0);
        for (size_t i = 0; i < x.size(); ++i)
        {
            const int d = n2d[i];
            if (own[i] == 1 && d >= 0 && d < s->numOwnedDofs && mask[d] && std::abs(x[i] - Box::x0) < 1e-5) target[d] = p;
        }
        upload(target, s->d_pPhiTargetDof);
        s->outletPressureLift = true;
    }
    // The flow through the pressure openings (u . A_b at the eligible outlets): in at x0, out at x1.
    std::array<double, 2> duct_fluxes() const
    {
        const auto own = host(s->ownershipMap());
        const auto out = host(s->d_faceFluxOutlet);
        const auto u   = host(s->d_u);
        const auto ox  = host(s->d_outletAreaVecX);
        const auto x   = host(domain->getNodeX());
        std::array<double, 2> q{0, 0};
        for (size_t i = 0; i < u.size(); ++i)
        {
            if (own[i] != 1 || !out[i]) continue;
            if (std::abs(x[i] - Box::x0) < 1e-5)
                q[0] -= u[i] * ox[i];
            else
                q[1] += u[i] * ox[i];
        }
        MPI_Allreduce(MPI_IN_PLACE, q.data(), 2, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
        return q;
    }
    // The openings' fluxes over all ranks: the inlet (u . A_in at the owned inlet nodes) and the
    // eligible outlets (u . A_b).
    std::array<double, 2> opening_fluxes() const
    {
        const auto own = host(s->ownershipMap());
        const auto out = host(s->d_faceFluxOutlet);
        const auto u = host(s->d_u);
        const auto v = host(s->d_v);
        const auto w = host(s->d_w);
        const auto ix = host(s->d_inletAreaVecX);
        const auto ox = host(s->d_outletAreaVecX);
        std::array<double, 2> q{0, 0};
        for (size_t i = 0; i < u.size(); ++i)
        {
            if (own[i] != 1) continue;
            q[0] += u[i] * ix[i];
            if (i < out.size() && out[i]) q[1] += u[i] * ox[i];
        }
        MPI_Allreduce(MPI_IN_PLACE, q.data(), 2, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
        return q;
    }
    // On the face flux itself, independently of the openings' terms and the cached balance: the net
    // interior flux out of the inlet plane's control volumes (their shared faces cancel), and into the
    // outlet plane's. faceFluxDivergence is owner-complete.
    std::array<double, 2> plane_fluxes() const
    {
        cstone::DeviceVector<double> d;
        faceFluxDivergence<Key, Real, Tag>(*s, d);
        const auto div = host(d);
        const auto own = host(s->ownershipMap());
        const auto x   = host(domain->getNodeX());
        std::array<double, 2> q{0, 0};
        for (size_t i = 0; i < div.size(); ++i)
        {
            if (own[i] != 1) continue;
            if (std::abs(x[i] - Box::x0) < 1e-5) q[0] += div[i];
            if (std::abs(x[i] - (Box::x0 + 1)) < 1e-5) q[1] -= div[i];
        }
        MPI_Allreduce(MPI_IN_PLACE, q.data(), 2, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
        return q;
    }
};

// Start from rest. For a unit square the odd sine modes solve
// du/dt - nu * Laplacian(u) = (p_left - p_right)/rho, with zero wall velocity.
// Integrating each mode over the section gives the signed discharge.
double duct_reference(double gradient, double nu, double time)
{
    const double pi = std::acos(-1.);
    double sum = 0;
    for (int m = 1; m <= 101; m += 2)
        for (int n = 1; n <= 101; n += 2)
        {
            const double k = m*m + n*n;
            sum += -std::expm1(-nu*pi*pi*k*time) / (k*m*m*n*n);
        }
    return 64 * gradient * sum / (nu * std::pow(pi, 6));
}

struct BoundaryFields
{
    int rank, numRanks, numOwnedDofs = 5;
    size_t nodeCount = 6;
    int pressurePinRank = -1, pressurePinDof = -1, pressurePinInteriorDof = -1;
    Real Uinf = 2, outletU = 3, pumpDp = 0;
    Real inletDirX = 1, inletDirY = 0, inletDirZ = 0;
    Real outletDirX = 0, outletDirY = 0, outletDirZ = 1;
    std::vector<int> wallNodes{0, 1}, inletNodes{1, 2, 2, 5, -1, 9}, extraNodes{3}, outletNodes;
    std::vector<Real> inletDirXPerNode{1, 1, 0, 1, 0, 0}, inletDirYPerNode{0, 0, 1, 0, 0, 0};
    std::vector<Real> inletDirZPerNode = std::vector<Real>(6, 0);
    cstone::DeviceVector<int> d_node_to_dof;
    cstone::DeviceVector<uint8_t> d_isBdryDof, d_isPressureBdryDof, d_isOpenFaceNode;
    cstone::DeviceVector<Real> d_uTarget, d_vTarget, d_wTarget, d_pPhiTargetDof, d_pPhiTargetDofBase;
};

// Deliberately permute the DOFs. Only the last rank has an outlet and the
// first valid entry in its list has a higher DOF than the next entry.
void check_boundary(int rank, int ranks)
{
    BoundaryFields s;
    s.rank = rank;
    s.numRanks = ranks;
    const bool last = rank == ranks - 1;
    if (last) s.outletNodes = {-1, 5, 3, 4};
    cstone::DeviceVector<uint8_t> owned;
    upload({1, 1, 1, 1, 1, 0}, owned);
    upload({4, 3, 2, 1, 0, 5}, s.d_node_to_dof);
    s.d_uTarget.resize(6);
    s.d_vTarget.resize(6);
    s.d_wTarget.resize(6);
    const std::vector<uint8_t> clear(5, 0);
    upload(clear, s.d_isBdryDof);
    upload(clear, s.d_isPressureBdryDof);
    mars::fem::ProjectionBoundary boundary;
    boundary.velocity(s, owned.data(), false);
    boundary.pressure(s, owned.data(), true, false, false);
    auto mask = clear;
    if (last) mask[1] = 1;
    require(host(s.d_isPressureBdryDof) == mask && s.pressurePinRank == ranks - 1 &&
            s.pressurePinDof == (last ? 1 : -1), "Outlet reference changed");
    require(host(s.d_isBdryDof) == std::vector<uint8_t>({uint8_t(last), 1, 1, 1, 1}) &&
            host(s.d_uTarget) == std::vector<Real>({0, 2, 0, last ? 0. : 2., 0, last ? 0. : 2.}) &&
            host(s.d_vTarget)[2] == 2 && host(s.d_wTarget)[3] == (last ? 3. : 0.) &&
            host(s.d_wTarget)[5] == (last ? 3. : 0.),
            "Wrong duplicate, corner or ghost velocity target");

    upload(clear, s.d_isPressureBdryDof);
    boundary.pressure(s, owned.data(), false, true, false);
    require(s.pressurePinRank == 0 && s.pressurePinInteriorDof == (rank == 0 ? 4 : -1) &&
            host(s.d_isPressureBdryDof) == clear, "Wrong Neumann reference or constrained opening");
    boundary.pressure(s, owned.data(), false, false, true);
    require(host(s.d_isPressureBdryDof) == clear, "Average pressure constrained an outlet");

    s.pumpDp = 8;
    upload(clear, s.d_isBdryDof);
    boundary.velocity(s, owned.data(), true);
    boundary.pressure(s, owned.data(), false, false, false);
    cstone::DeviceVector<Real> pressure(6);
    boundary.seedPressure(pressure.data(), owned.data(), Real(4));
    require(host(s.d_isBdryDof) == std::vector<uint8_t>({0, 1, 0, 1, 1}) &&
            host(s.d_isPressureBdryDof) == std::vector<uint8_t>({uint8_t(last), uint8_t(last), 1, 1, 0}) &&
            host(s.d_pPhiTargetDofBase) == std::vector<Real>({0, 0, 8, 8, 0}) &&
            host(s.d_isOpenFaceNode) == std::vector<uint8_t>({0, 1, 1, uint8_t(last), uint8_t(last), 1}) &&
            host(pressure) == std::vector<Real>({0, 4, 4, 0, 0, 0}), "Wrong pressure-driven boundary");
}

// Exercise all seven hooks on the real solve, then restart with the default policy.
struct DuctOperators : mars::fem::ProjectionOperators
{
    std::string order;
    template<class S, class R>
    void predict(S& s, R dt, R rho) { order += 'P'; ProjectionOperators::predict(s, dt, rho); }
    template<class S, class R>
    void diffuse(S& s, R dt) { order += 'D'; ProjectionOperators::diffuse(s, dt); }
    template<class S, class R, class... Args>
    void pressure(S& s, R dt, R rho, Args... args)
    {
        order += 'S';
        ProjectionOperators::pressure(s, dt, rho, args...);
    }
    template<class S, class Correct>
    void correct(S& s, Correct& component, bool inPlace)
    {
        order += 'C';
        ProjectionOperators::correct(s, component, inPlace);
    }
    template<class S, class R>
    void correctFlux(S& s, R scale) { order += 'F'; ProjectionOperators::correctFlux(s, scale); }
    template<class S>
    void fluxBalance(S& s) { order += 'B'; ProjectionOperators::fluxBalance(s); }
    template<class S, class R>
    void continuity(S& s, R dt, R rho) { order += 'V'; ProjectionOperators::continuity(s, dt, rho); }
};

void check_duct(int rank, int ranks, double direction)
{
    using Stepper = NSStepper<Key, Real, mars::HexTag>;
    using Flow = mars::fem::ProjectionFlow<Stepper, Real>;
    constexpr double dt = .02, nu = .1, rho = 1., drop = .1;
    constexpr int steps = 20;
    Box box{12};
    box.square = true;
    auto domain = make_domain<mars::HexTag>(box, rank, ranks);
    const auto x = host(domain->getNodeX()), y = host(domain->getNodeY()), z = host(domain->getNodeZ());
    std::vector<double> area(x.size()), zero(x.size()), p(x.size());
    auto configure = [&](Stepper& s) {
        s.bcKind = Stepper::BCKind::Pump;
        s.Uinf = s.uinfBase = 0;
        s.pumpZeroIC = true;
        s.pressureSolve = PressureSolveKind::DDT;
        s.useLegacyGradient = false;
        s.useBdf2 = false;
        s.outletDoNothing = s.useDirichletLift = true;
        s.useFaceFlux = s.implicitAdvection = s.faceFluxConvection = true;
        // Both openings have prescribed physical pressure. No extra backflow stress.
        s.faceFluxBackflowBeta = 0.;
        for (size_t i = 0; i < x.size(); ++i)
        {
            const double a = x[i] - Box::x0, b = y[i] - Box::y0, c = z[i] - Box::z0;
            p[i] = drop * (direction > 0 ? 1. - a : a);
            if (b < 1e-5 || b > 1.-1e-5 || c < 1e-5 || c > 1.-1e-5)
                s.wallNodes.push_back(int(i));
            else if (a < 1e-5 || a > 1.-1e-5)
            {
                s.outletNodes.push_back(int(i));
                area[i] = (a < .5 ? -1. : 1.) / (box.cells * box.cells);
                p[i] = direction * area[i] < 0. ? drop : 0.;
            }
        }
        upload(zero, s.d_inletAreaVecX);
        upload(zero, s.d_inletAreaVecY);
        upload(zero, s.d_inletAreaVecZ);
        upload(area, s.d_outletAreaVecX);
        upload(zero, s.d_outletAreaVecY);
        upload(zero, s.d_outletAreaVecZ);
        auto flow = std::make_unique<Flow>(s, dt, nu, rho, CvfemKernelVariant::Tensor);
        s.outletPressureLift = true;
        const auto id = host(s.d_node_to_dof);
        const auto own = host(s.ownershipMap());
        std::vector<double> target(s.numOwnedDofs, 0.);
        for (size_t i = 0; i < x.size(); ++i)
            if (own[i] == 1 && area[i] != 0.) target.at(id[i]) = p[i];
        upload(target, s.d_pPhiTargetDof);
        return flow;
    };
    Stepper s(*domain, SolverKind::Hypre, 256, 2000, 1e-10, rank, ranks);
    auto flow = configure(s);
    upload(zero, s.d_u);
    upload(zero, s.d_v);
    upload(zero, s.d_w);
    upload(p, s.d_p);
    flow->startFromFields();
    const auto own = host(s.ownershipMap());
    DuctOperators ops;
    for (int step = 1; step <= steps; ++step)
    {
        ops.order.clear();
        require(flow->step(ops) && pressure_solve_succeeded(s), "Square duct solve failed");
        require(ops.order == "PDSCFBV", "Incorrect order of projection operations");
        require(s.lastFaceFluxDivMax < 1e-8, "Square duct continuity failed");
    }
    const auto u = host(s.d_u);
    double q[2] = {};
    for (size_t i = 0; i < x.size(); ++i)
        if (own[i] == 1) q[area[i] > 0.] += u[i] * std::abs(area[i]);
    MPI_Allreduce(MPI_IN_PLACE, q, 2, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    const double exact = duct_reference(direction * drop / rho, nu, steps * dt);
    if (!rank) std::cout << "Duct Q_left=" << q[0] << " Q_right=" << q[1] << " exact=" << exact << std::endl;
    require(std::abs(q[0] - q[1]) < 1e-7, "Duct opening flux mismatch");
    require(std::abs(q[0] / exact - 1.) < .10, "Duct discharge outside discretisation tolerance");

    // Backward Euler on the same partition. Advance once from the saved state
    // and once uninterrupted. The transport flux includes a pressure correction.
    Stepper restart(*domain, SolverKind::Hypre, 256, 2000, 1e-10, rank, ranks);
    auto resumed = configure(restart);
    resumed->resume([&](Stepper& r) {
        r.d_u = s.d_u;
        r.d_v = s.d_v;
        r.d_w = s.d_w;
        r.d_p = s.d_p;
        r.d_faceFlux = s.d_faceFlux;
        r.d_faceFluxTargetPrev = s.d_faceFluxTargetPrev;
        r.bdfStep = s.bdfStep;
        return host(r.d_node_to_dof) == host(s.d_node_to_dof);
    });
    require(host(restart.d_faceFlux) == host(s.d_faceFlux), "Restart changed the corrected transport flux");
    require(flow->step() && resumed->step(), "Restart check failed to advance");
    auto compare = [&](const auto& a, const auto& b) {
        const auto left = host(a), right = host(b);
        bool same = left.size() == right.size();
        for (size_t i = 0; same && i < left.size(); ++i) same = std::abs(left[i] - right[i]) < 1e-7;
        require(same, "Restart changed the next step");
    };
    compare(s.d_u, restart.d_u);
    compare(s.d_v, restart.d_v);
    compare(s.d_w, restart.d_w);
    compare(s.d_p, restart.d_p);
    compare(s.d_faceFlux, restart.d_faceFlux);
}

template<class Tag>
void check_conservation(int rank, int ranks, PressureSolveKind solve, bool source)
{
    Case<Tag> c(rank, ranks, solve, source);
    c.flow->startFromFields();
    const double inflow = 1. * c.box.ly * c.box.lz;  // Uinf times the inlet's area
    for (int step = 0; step < 4; ++step)
    {
        require(c.flow->step(), "Flow step failed");
        require(pressure_solve_succeeded(*c.s), "The pressure solve did not converge");
        const auto q     = c.opening_fluxes();
        const auto plane = c.plane_fluxes();
        if (rank == 0)
            std::cout << std::scientific << "step " << step << ": max |CV balance| " << c.s->lastFaceFluxDivMax
                      << ", sum " << c.s->lastFaceFluxDivSum << "; inflow " << -q[0] << " (prescribed), "
                      << plane[0] << " (face flux out of the inlet plane); outflow " << q[1] << " (u . A_b), "
                      << plane[1] << " (face flux into the outlet plane); pressure iterations "
                      << c.s->lastPressureIters << std::defaultfloat << "\n";
        // Every control volume, openings included, balances to the solve's tolerance.
        require(c.s->lastFaceFluxDivMax <= 1e-7 * inflow, "A control volume does not balance");
        // The inlet carries Uinf times its area in, and the outlets carry it out.
        require(std::abs(q[0] + inflow) <= 1e-12 * inflow, "The inlet flux is not Uinf times its area");
        require(std::abs(q[0] + q[1]) <= 1e-7 * inflow, "The openings' fluxes do not sum to zero");
        // Independently of the openings' terms: the face flux carries the inflow out of the inlet plane
        // and into the outlet plane.
        require(std::abs(plane[0] - inflow) <= 1e-7 * inflow, "The face flux does not carry the inflow off the inlet");
        require(std::abs(plane[1] - inflow) <= 1e-7 * inflow, "The face flux does not carry the inflow to the outlet");
    }
}

struct FreshVelocitySetup : mars::fem::ProjectionOperators
{
    template<class S, class R>
    void diffuse(S& s, R dt) const { runImplicitDiffusionStep(s, dt, /*reuse_velocity_setup=*/false); }
};

void check_velocity_sweep(int rank, int ranks)
{
    using Stepper = NSStepper<Key, Real, mars::HexTag>;
    using Flow = mars::fem::ProjectionFlow<Stepper, Real>;
    Box box{6};
    auto domain = make_domain<mars::HexTag>(box, rank, ranks);
    auto configure = [&](Stepper& s) {
        s.Uinf = s.uinfBase = 1.;
        s.pumpZeroIC = true;
        s.bcKind = Stepper::BCKind::Pump;
        s.pressureSolve = PressureSolveKind::DDT;
        s.useLegacyGradient = false;
        s.outletDoNothing = s.useDirichletLift = s.useOpeningFluxSource = true;
        s.useBdf2 = s.useFaceFlux = s.implicitAdvection = s.faceFluxConvection = s.useSupg = true;
        openings(s, *domain, box, true, /*slip_z=*/true);
        auto flow = std::make_unique<Flow>(s, .001, .01, 1., CvfemKernelVariant::Tensor);
        flow->startFromFields();
        return flow;
    };
    Stepper shared(*domain, SolverKind::Hypre, 256, 2000, 1e-10, rank, ranks);
    Stepper fresh(*domain, SolverKind::Hypre, 256, 2000, 1e-10, rank, ranks);
    auto flow = configure(shared);
    auto reference = configure(fresh);
    FreshVelocitySetup independent;
    const auto slip = host(shared.d_isSlipNode[2]);
    require(shared.slipActive[2] && !shared.slipActive[0] && !shared.slipActive[1] &&
            slip.size() == shared.nodeCount, "Expected z slip only");
    int count = int(std::count(slip.begin(), slip.end(), uint8_t(1)));
    MPI_Allreduce(MPI_IN_PLACE, &count, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    require(count > 0, "Missing slip nodes");
    auto compare = [](const auto& a, const auto& b) {
        const auto x = host(a), y = host(b);
        bool same = x.size() == y.size();
        for (size_t i = 0; same && i < x.size(); ++i)
            same = std::isfinite(y[i]) && std::abs(x[i] - y[i]) <= 1e-7 * std::max(1., std::abs(y[i]));
        require(same, "Velocity setup reuse changed the projection");
    };
    // Cross the BDF1 to BDF2 transition and rebuild convection from each updated flux.
    for (int step = 0; step < 4; ++step)
    {
        require(reference->step(independent), "Fresh velocity solve failed");
        require(flow->step(), "Shared velocity solve failed");
        compare(shared.d_uStarStar, fresh.d_uStarStar);
        compare(shared.d_vStarStar, fresh.d_vStarStar);
        compare(shared.d_wStarStar, fresh.d_wStarStar);
        compare(shared.d_u, fresh.d_u);
        compare(shared.d_v, fresh.d_v);
        compare(shared.d_w, fresh.d_w);
        compare(shared.d_p, fresh.d_p);
        compare(shared.d_faceFlux, fresh.d_faceFlux);
        const auto w = host(shared.d_w);
        bool normal_zero = true;
        for (size_t i = 0; i < slip.size(); ++i)
            if (slip[i] && w[i] != 0.) normal_zero = false;
        require(normal_zero && shared.lastFaceFluxDivMax < 1e-7 * box.ly * box.lz,
                "Velocity setup reuse broke slip or flux balance");
    }

    // Hypre can return early on a zero component after a nonzero solve.
    VelocitySweep<Real> sweep;
    auto solve = [&](Real rhs) {
        cstone::DeviceVector<Real> b(shared.numOwnedDofs, rhs), x(shared.numTotalDofs, 0.), q(shared.nodeCount, 0.);
        return solveOneComponent<Key, Real, mars::HexTag>(shared, b, x, q, shared.Avel, KrylovHint::GMRES,
                                                         false, nullptr, nullptr, true, &sweep);
    };
    require(solve(1.) > 0, "Nonzero velocity solve failed");
    require(solve(0.) == 0, "Zero velocity component did not converge immediately");
    require(sweep.solver && sweep.solver->get_setup_count() == 1 &&
            sweep.solver->getLastSolutionMax() == 0. && sweep.solver->getLastFinalResidual() == 0.,
            "Expected one setup and an exact zero solution and residual");
}

// The pressure solve's setup kept from step to step against one per solve: the same flow, also when the
// penalty or the step's dt changes the matrix, and one setup per matrix.
template<class Tag>
void check_pressure_setup(int rank, int ranks)
{
    Regime regime;
    regime.convection = true;
    Case<Tag> kept(rank, ranks, PressureSolveKind::DDT, true, true, Box(6), regime);
    Case<Tag> fresh(rank, ranks, PressureSolveKind::DDT, true, true, Box(6), regime, kept.domain);
    fresh.s->keepPressureSetup = false;
    kept.flow->startFromFields();
    fresh.flow->startFromFields();
    // The Brinkman penalty of a solid that fills the box up to x = x0 + end.
    auto penalise = [](Case<Tag>& c, double end) {
        auto W       = host(c.s->d_massNode);
        const auto x = host(c.domain->getNodeX());
        for (size_t i = 0; i < W.size(); ++i)
            if (x[i] - Box::x0 > end) W[i] = 0;
        cstone::DeviceVector<Real> d;
        upload(W, d);
        setPenalisedProjection(*c.s, d.data(), 1e4);
    };
    // The largest difference over all ranks, relative to scale.
    auto difference = [](const auto& a, const auto& b, double scale) {
        const auto x = host(a), y = host(b);
        double d = x.size() == y.size() ? 0 : 1e300;
        for (size_t i = 0; d < 1e300 && i < x.size(); ++i)
            d = std::isfinite(x[i]) && std::isfinite(y[i]) ? std::max(d, std::abs(x[i] - y[i]) / scale) : 1e300;
        MPI_Allreduce(MPI_IN_PLACE, &d, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
        return d;
    };
    // BDF1, BDF2 (another dt in beta), the same matrix twice, a larger solid, the same matrix.
    const int setups[] = {1, 2, 2, 2, 3, 3};
    for (int step = 0; step < 6; ++step)
    {
        if (step == 0 || step == 4)
        {
            penalise(kept, step ? .6 : .3);
            penalise(fresh, step ? .6 : .3);
        }
        require(fresh.flow->step(), "The step with a fresh setup failed");
        require(kept.flow->step(), "The step with a kept setup failed");
        const auto p = host(fresh.s->d_p);
        double largest = 1;
        for (double value : p) largest = std::max(largest, std::abs(value));
        MPI_Allreduce(MPI_IN_PLACE, &largest, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
        const double dp = difference(kept.s->d_p, fresh.s->d_p, largest);
        const double du = std::max({difference(kept.s->d_u, fresh.s->d_u, 1), difference(kept.s->d_v, fresh.s->d_v, 1),
                                    difference(kept.s->d_w, fresh.s->d_w, 1)});
        const double df = difference(kept.s->d_faceFlux, fresh.s->d_faceFlux, 1);
        if (rank == 0)
            std::cout << "kept against fresh setup, step " << step << ": pressure " << dp << ", velocity " << du
                      << ", face flux " << df << "\n";
        require(std::max({dp, du, df}) <= 1e-7, "Keeping the pressure setup changed the flow");
        require(kept.s->pressureSolver && kept.s->pressureSolver->get_setup_count() == setups[step],
                "Expected one pressure setup per matrix");
        require(!fresh.s->pressureSolver, "keepPressureSetup = false kept a solver");
    }

    // Hypre returns early on a zero and on a nonfinite right-hand side, after a solve that left its residual.
    auto& s    = *kept.s;
    auto solve = [&](Real rhs) {
        cstone::DeviceVector<Real> b(s.numOwnedDofs, rhs), x(s.numTotalDofs, 0.), q(s.nodeCount, 0.);
        return solveOneComponent<Key, Real, Tag>(s, b, x, q, s.Apre, KrylovHint::GMRES);
    };
    require(solve(1.) > 0, "Nonzero pressure solve failed");
    require(solve(0.) == 0 && s.pressureSolver->getLastFinalResidual() == 0., "A zero right-hand side is not solved at once");
    require(s.pressureSolver->get_setup_count() == 3, "The same matrix was set up again");
    require(solve(std::numeric_limits<Real>::quiet_NaN()) == -2, "A nonfinite right-hand side passed as solved");
    require(solve(1.) > 0 && s.pressureSolver->get_setup_count() == 4, "The solve after a failed one needs a new setup");
    s.tolerance *= .1;
    require(solve(1.) > 0 && s.pressureSolver->get_setup_count() == 5, "A new tolerance needs a new setup");
}

// The exact flow rate through a square duct of side 1 at pressure gradient G (White, Viscous Fluid Flow,
// 3rd ed., eq. 3-49 with a = b = 1/2): 0.0351443 G / mu.
double duct_flow_rate(double G, double mu)
{
    double sum = 0;
    for (int i = 1; i < 200; i += 2) sum += std::tanh(i * M_PI / 2) / std::pow(double(i), 5);
    return G / (12 * mu) * (1 - 192 / std::pow(M_PI, 5) * sum);
}

// The duct 1 x 1 x 1 from rest to t = 4, sixteen decay times 1 / (2 pi^2 nu): the flow rate over the
// exact one, less 1. Mean velocity 1, Re 5. The same time step on every mesh: the bracket is
// proportional to it, and so is the tets' steady state's coupling (README).
// beta_per_node: beta at the plane x0 and 1 elsewhere, per node, over a scalar beta of 1.
template<class Tag>
double duct_error(int rank, int ranks, int cells, double beta, bool beta_per_node = false)
{
    Regime regime;
    regime.convection = true;
    regime.beta       = beta_per_node ? 1 : beta;
    regime.nu         = .2;
    regime.dt         = 1. / 32;
    regime.pressure   = regime.nu / duct_flow_rate(1, 1);
    Case<Tag> c(rank, ranks, PressureSolveKind::DDT, true, true, Box(cells, 1, 1), regime);
    c.s->faceFluxRcScale = 1;
    if (beta_per_node)
    {
        const auto x = host(c.domain->getNodeX());
        std::vector<double> b(x.size(), 1);
        for (size_t i = 0; i < x.size(); ++i)
            if (std::abs(x[i] - Box::x0) < 1e-5) b[i] = beta;
        upload(b, c.s->d_faceFluxBackflowBetaNode);
    }
    const double exact = duct_flow_rate(regime.pressure, regime.nu);
    const int steps    = 128;
    double before      = 0;
    for (int step = 0; step < steps; ++step)
    {
        if (step == steps - 1) before = c.duct_fluxes()[1];
        runNsStep(*c.s, regime.dt, regime.nu, 1.);
        require(pressure_solve_succeeded(*c.s), "The pressure solve did not converge");
    }
    const auto q       = c.duct_fluxes();
    const auto plane   = c.plane_fluxes();
    const double error = q[1] / exact - 1;
    if (rank == 0)
        std::cout << std::scientific << "duct: " << cells << " cells, beta " << beta << ": Q in " << q[0] << ", out "
                  << q[1] << " (u . A_b), " << plane[0] << ", " << plane[1] << " (face flux); exact " << exact
                  << "; error " << error << "; last step's change " << std::abs(q[1] - before) / exact
                  << std::defaultfloat << "\n";
    require(std::abs(q[1] - before) <= 1e-5 * exact, "The duct flow is not steady");
    require(std::abs(q[0] - q[1]) <= 1e-6 * exact, "The duct's inflow and outflow differ");
    require(std::abs(plane[0] - q[0]) <= 1e-6 * exact && std::abs(plane[1] - q[1]) <= 1e-6 * exact,
            "The face flux and the openings' velocity carry different flow rates");
    return error;
}

// Measured at beta 0, 8 and 16 cells: Hex8 -2.1 % and -0.4 %, Tet4 -5.0 % and -3.0 %; at beta 1 -21 to
// -23 % on both.
template<class Tag>
void check_steady_duct(int rank, int ranks)
{
    constexpr bool hex = std::is_same_v<Tag, mars::HexTag>;
    const double coarse = duct_error<Tag>(rank, ranks, 8, 0), fine = duct_error<Tag>(rank, ranks, 16, 0);
    const double order = std::log2(std::abs(coarse) / std::abs(fine));
    if (rank == 0) std::cout << "duct: observed order of the flow rate, beta 0: " << order << "\n";
    require(std::abs(fine) <= (hex ? .01 : .04), "The duct's flow rate is off the exact one");
    require(order >= (hex ? 1.5 : .5), "The duct's flow rate does not converge to the exact one");
    // The control: with the entering momentum dropped the flow rate is short, and refining does not help.
    const double dropped8 = duct_error<Tag>(rank, ranks, 8, 1), dropped16 = duct_error<Tag>(rank, ranks, 16, 1);
    require(dropped8 < -.15 && dropped16 < -.15, "Dropping the entering momentum (beta 1) did not cost flow rate");
}

void check_duct_beta_node(int rank, int ranks)
{
    const double scalar = duct_error<mars::HexTag>(rank, ranks, 8, 0), node = duct_error<mars::HexTag>(rank, ranks, 8, 0, true);
    if (rank == 0) std::cout << std::scientific << "duct: beta per node against the scalar: " << node - scalar << std::defaultfloat << "\n";
    require(std::abs(node - scalar) <= 1e-7, "The beta per node does not reproduce the scalar one");
}

// v's rate of fall over the first step, over a, from u = (1, a (x - x0), 0): {min, max} over the owned
// nodes two cells or more off the boundary, which one short step does not reach. Exact: 1.
template<class Tag>
std::array<double, 2> first_step_rate(int rank, int ranks, bool init)
{
    constexpr double a = .1;
    Regime regime;
    regime.convection = true;
    regime.nu         = 1e-4;
    Case<Tag> c(rank, ranks, PressureSolveKind::DDT, true, true, Box(6), regime);
    auto& s        = *c.s;
    const auto own = host(s.ownershipMap());
    const auto x   = host(c.domain->getNodeX());
    const auto y   = host(c.domain->getNodeY());
    const auto z   = host(c.domain->getNodeZ());
    // The owned values only: initFaceFluxFromVelocity refreshes the ghosts.
    std::vector<double> u(x.size(), 0), v(x.size(), 0), w(x.size(), 0);
    for (size_t i = 0; i < x.size(); ++i)
    {
        if (own[i] != 1) continue;
        u[i] = 1;
        v[i] = a * (x[i] - Box::x0);
    }
    upload(u, s.d_u);
    upload(v, s.d_v);
    upload(w, s.d_w);
    if (init)
    {
        initFaceFluxFromVelocity(s);
        const auto plane    = c.plane_fluxes();
        const double inflow = c.box.ly * c.box.lz;
        require(std::abs(plane[0] - inflow) <= 1e-2 * inflow && std::abs(plane[1] - inflow) <= 1e-2 * inflow,
                "The initial face flux does not carry the initial velocity");
    }
    runNsStep(s, regime.dt, regime.nu, 1.);
    require(pressure_solve_succeeded(s), "The pressure solve did not converge");
    const auto after = host(s.d_vStarStar);  // before the projection
    const double off = 1.7 / c.box.cells;    // two cells, less the interior nodes' warp
    std::array<double, 2> rate{1e300, -1e300};
    for (size_t i = 0; i < x.size(); ++i)
    {
        const double X = x[i] - Box::x0, Y = (y[i] - Box::y0) / c.box.ly, Z = (z[i] - Box::z0) / c.box.lz;
        if (own[i] != 1 || std::min({X, 1 - X, Y, 1 - Y, Z, 1 - Z}) < off) continue;
        const double r = (v[i] - after[i]) / (regime.dt * a);
        rate           = {std::min(rate[0], r), std::max(rate[1], r)};
    }
    MPI_Allreduce(MPI_IN_PLACE, &rate[0], 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, &rate[1], 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    if (rank == 0)
        std::cout << "first step, " << (init ? "with" : "without") << " initFaceFluxFromVelocity: -dv/dt / a in ["
                  << rate[0] << ", " << rate[1] << "], exact 1\n";
    return rate;
}

template<class Tag>
void check_first_step(int rank, int ranks)
{
    const auto with = first_step_rate<Tag>(rank, ranks, true);
    require(with[0] > .9 && with[1] < 1.1, "The first step does not convect the initial velocity");
    const auto without = first_step_rate<Tag>(rank, ranks, false);
    require(std::abs(without[0]) < .01 && std::abs(without[1]) < .01,
            "The control convects without an initial face flux");
}

// One step of the cavity at rest from p = x + y / 2 - z, on every rank: what is left of the pressure's
// range. Checks the mask of the prescribed velocities on every local node, ghosts included.
template<class Tag>
double cavity_pressure_left(int rank, int ranks, int smooth_mode)
{
    using Stepper = NSStepper<Key, Real, Tag>;
    const Box box(6);
    auto domain         = make_domain<Tag>(box, rank, ranks);
    Stepper s(*domain, SolverKind::Hypre, 256, 2000, 1e-12, rank, ranks);
    s.bcKind            = Stepper::BCKind::Cavity;
    s.lidU              = 0;
    s.pressureSolve     = PressureSolveKind::DDT;
    s.useLegacyGradient = false;
    s.useFaceFlux       = true;
    s.faceFluxRcScale   = 1;
    s.faceFluxRcSmoothMode = smooth_mode;
    // Next to no viscosity: u** is then -dt/rho grad p at the free nodes, which the bracket takes out.
    const double nu = 1e-10, dt = .001;
    setupNSStepper(s, nu, dt, CvfemKernelVariant::Tensor);

    const auto x = host(domain->getNodeX());
    const auto y = host(domain->getNodeY());
    const auto z = host(domain->getNodeZ());
    const auto fixed = host(s.d_isBdryNode);  // built for modes 1 and 2 only
    require(smooth_mode == 0 || fixed.size() == x.size(), "The cavity has no mask of its prescribed velocities");
    bool same = true;
    std::vector<double> p(x.size());
    for (size_t i = 0; i < x.size(); ++i)
    {
        const double X = x[i] - Box::x0, Y = y[i] - Box::y0, Z = z[i] - Box::z0;
        const bool wall = std::min({X, 1 - X, Y, box.ly - Y, Z, box.lz - Z}) < 1e-5;
        same            = same && (smooth_mode == 0 || wall == (fixed[i] != 0));
        p[i]            = X + Y / 2 - Z;
    }
    require(same, "The mask of the prescribed velocities is not the cavity's walls");
    upload(p, s.d_p);
    runNsStep(s, dt, nu, 1.);
    require(pressure_solve_succeeded(s), "The pressure solve did not converge");

    const auto own = host(s.ownershipMap());
    const auto q   = host(s.d_p);
    std::array<double, 4> range{1e300, 1e300, 1e300, 1e300};  // min p, min -p, before and after
    for (size_t i = 0; i < q.size(); ++i)
    {
        if (own[i] != 1) continue;
        range = {std::min(range[0], p[i]), std::min(range[1], -p[i]), std::min(range[2], q[i]), std::min(range[3], -q[i])};
    }
    MPI_Allreduce(MPI_IN_PLACE, range.data(), 4, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
    const double left = (range[2] + range[3]) / (range[0] + range[1]);
    if (rank == 0)
        std::cout << std::scientific << "cavity: smooth mode " << smooth_mode << ": pressure range left after one step "
                  << left << std::defaultfloat << "\n";
    return left;
}

template<class Tag>
void check_cavity(int rank, int ranks)
{
    require(cavity_pressure_left<Tag>(rank, ranks, 1) <= 1e-6, "Mode 1 keeps a pressure gradient at the cavity's walls");
    require(cavity_pressure_left<Tag>(rank, ranks, 2) <= 1e-6, "Mode 2 keeps a pressure gradient at the cavity's walls");
    // The control: with the walls' gradient in the bracket the pressure survives.
    require(cavity_pressure_left<Tag>(rank, ranks, 0) >= 1e-2, "Mode 0 does not show the walls' gradient");
}

void rejected_without_mutation(NSStepper<Key, Real, mars::TetTag>& s)
{
    const auto p = host(s.d_p);
    const auto u = host(s.d_u);
    const auto v = host(s.d_v);
    const auto w = host(s.d_w);
    const int history = s.bdfStep;
    bool rejected     = false;
    try
    {
        runNsStep(s, .001, .01, 1.);
    }
    catch (const std::invalid_argument&)
    {
        rejected = true;
    }
    require(rejected, "An unsupported face-flux configuration was accepted on a rank");
    require(p == host(s.d_p) && u == host(s.d_u) && v == host(s.d_v) && w == host(s.d_w) && s.bdfStep == history,
            "A rejected step changed the state");
}
// One GMRES iteration and an acceptance residual nothing reaches: the pressure solve fails.
void check_failed_solve(int rank, int ranks)
{
    Case<mars::TetTag> c(rank, ranks, PressureSolveKind::DDT, true);
    c.s->maxIter   = 1;
    c.s->tolerance = 1e-300;
    setenv("MARS_HYPRE_ACCEPT_RES", "1e-300", 1);
    c.flow->startFromFields();
    require(!c.flow->step(), "Flow accepted a failed solve");
    unsetenv("MARS_HYPRE_ACCEPT_RES");
    if (rank == 0) std::cout << "failed: pressure solve returned " << c.s->lastPressureIters << "\n";
    require(c.s->lastPressureIters == -2, "The forced pressure failure did not return -2");
    require(!pressure_solve_succeeded(*c.s), "The convergence check accepted a failed pressure solve");
}

void check_rejections(int rank, int ranks)
{
    const bool inject = rank == ranks - 1;  // on one rank only: the refusal must be collective
    {
        Case<mars::TetTag> c(rank, ranks, PressureSolveKind::DDT, true);
        auto& s = *c.s;
        if (inject)
        {
            s.pressureSolve     = PressureSolveKind::K;
            s.useLegacyGradient = true;
        }
        rejected_without_mutation(s);
        s.pressureSolve     = PressureSolveKind::DDT;
        s.useLegacyGradient = false;
        if (inject) s.solverKind = SolverKind::CG;
        rejected_without_mutation(s);
        s.solverKind = SolverKind::Hypre;
        if (inject) setenv("MARS_HYPRE_USE_DDT", "1", 1);
        rejected_without_mutation(s);
        unsetenv("MARS_HYPRE_USE_DDT");
        if (inject) s.d_faceFluxBackflowBetaNode.resize(s.nodeCount + 1);
        rejected_without_mutation(s);
        s.d_faceFluxBackflowBetaNode.resize(0);
        if (ranks > 1)  // set on the other ranks, missing on this one
        {
            s.d_faceFluxBackflowBetaNode.resize(inject ? 0 : s.nodeCount);
            rejected_without_mutation(s);
            s.d_faceFluxBackflowBetaNode.resize(0);
        }
        const bool implicit = s.implicitAdvection;
        if (inject)
        {
            s.faceFluxConvection = true;
            s.implicitAdvection = false;
        }
        rejected_without_mutation(s);
        s.faceFluxConvection = false;
        s.implicitAdvection = implicit;
        // The restored configuration steps.
        runNsStep(s, .001, .01, 1.);
        require(pressure_solve_succeeded(s), "The pressure solve did not converge");
    }
    // No eligible outlet (zero outlet areas) and no pin: no pressure gauge.
    Case<mars::TetTag> c(rank, ranks, PressureSolveKind::DDT, true, false);
    rejected_without_mutation(*c.s);
}

// The first face joins nodes 0 and 1. Use a unit hex, p=x+2y+3z
// and a test area (1,1,1) to make every gradient component visible.
void check_boundary_terms()
{
    cstone::DeviceVector<Key> nodes;
    upload<Key>({0, 1, 2, 3, 4, 5, 6, 7}, nodes);
    const Key* c = nodes.data();
    cstone::DeviceVector<Real> x, y, z, p, zero(8, 0.), one(12, 1.), two(8, 2.), three(8, 3.), beta(8, .5), flux(12);
    upload<Real>({0, 1, 1, 0, 0, 1, 1, 0}, x);
    upload<Real>({0, 0, 1, 1, 0, 0, 1, 1}, y);
    upload<Real>({0, 0, 0, 0, 1, 1, 1, 1}, z);
    upload<Real>({0, 1, 3, 2, 3, 4, 6, 5}, p);
    cstone::DeviceVector<uint8_t> wall, slip;
    upload<uint8_t>({1, 0, 0, 0, 0, 0, 0, 0}, wall);
    upload<uint8_t>({0, 1, 0, 0, 0, 0, 0, 0}, slip);
    // The compact term is 6/4. The smooth term is 6/4 without masks,
    // 5/8 after masking, and 5/4 when weighted at the nodes.
    const Real expected[] = {0., -.875, -.25};
    for (int mode = 0; mode < 3; ++mode)
    {
        faceFluxPredictKernel<Key, Real, mars::HexTag><<<1, 32>>>(
            c, c + 1, c + 2, c + 3, c + 4, c + 5, c + 6, c + 7, x.data(), y.data(), z.data(),
            zero.data(), zero.data(), zero.data(), p.data(), one.data(), two.data(), three.data(), beta.data(),
            one.data(), one.data(), one.data(), 1., 1, mode, wall.data(), slip.data(), nullptr, nullptr, flux.data(), 1);
        cudaCheckError();
        require(std::abs(host(flux)[0] - expected[mode]) < 1e-12, "Wrong pressure flux at a fixed or slip wall");
    }

    // Two inflows with different coefficients, one outflow and one fixed row.
    cstone::DeviceVector<uint8_t> outlet(4, 1), fixed;
    cstone::DeviceVector<int> indices;
    cstone::DeviceVector<Real> velocity, coeff;
    upload<int>({0, 1, 2, 3}, indices);
    upload<uint8_t>({0, 0, 0, 1}, fixed);
    upload<Real>({-2, -2, 2, 2}, velocity);
    upload<Real>({0, 1, 1, 0}, coeff);
    for (bool local : {false, true})
    {
        cstone::DeviceVector<Real> diag(4, 0.);
        faceFluxOutletConvectionKernel<Real><<<1, 32>>>(
            outlet.data(), velocity.data(), zero.data(), zero.data(), one.data(), zero.data(), zero.data(),
            indices.data(), fixed.data(), indices.data(), diag.data(), 4, 4, .5, local ? coeff.data() : nullptr);
        cudaCheckError();
        const std::vector<Real> target = {local ? -2. : -1., local ? 0. : -1., 2., 0.};
        require(host(diag) == target, "Unexpected diagonal for inflow or outflow");
    }
}

void check_projection_exchange(int rank, int ranks)
{
    auto domain = make_domain<mars::HexTag>(Box(6), rank, ranks);
    const size_t n = domain->getNodeX().size();
    cstone::DeviceVector<Real> scalar[3], packed[3];
    // Small integers make sums exact regardless of the order of the atomic additions.
    for (int c = 0; c < 3; ++c)
    {
        std::vector<Real> values(n);
        for (size_t i = 0; i < n; ++i) values[i] = 10000 * (rank + 1) + 1000 * c + i;
        upload(values, scalar[c]);
        upload(values, packed[c]);
    }
    for (int pass = 0; pass < 2; ++pass)
    {
        for (auto& v : scalar) domain->reverseExchangeNodeHaloAdd(v);
        domain->reverseExchangeNodeHaloAdd3(packed[0], packed[1], packed[2]);
        for (int c = 0; c < 3; ++c) require(host(scalar[c]) == host(packed[c]), "Gradient owner sum changed");

        for (auto& v : scalar) domain->exchangeNodeHalo(v);
        domain->exchangeNodeHalo3(packed[0], packed[1], packed[2]);
        for (int c = 0; c < 3; ++c) require(host(scalar[c]) == host(packed[c]), "Gradient ghost copy changed");
    }

    // Exclude a constrained node, a ghost and a periodic copy. Only rank zero contributes.
    cstone::DeviceVector<Real> r, z;
    cstone::DeviceVector<int> dof, partner;
    cstone::DeviceVector<uint8_t> owner;
    upload<Real>({2, -3, 8, 9, 10}, r);
    upload<Real>({3, 4, 2, 2, 2}, z);
    upload<int>({0, 1, -1, 2, 3}, dof);
    upload<int>({-1, -1, -1, -1, 0}, partner);
    upload<uint8_t>({1, 1, 1, 0, 1}, owner);
    const size_t count = rank == 0 ? 5 : 0;
    const auto dots = mars::fem::ownedResidualDots(r.data(), z.data(), dof.data(), owner.data(), count, partner.data());
    require(dots.rr == 13 && dots.rz == -6, "Masked pressure products changed");
    const auto free = mars::fem::ownedResidualDots(r.data(), z.data(), dof.data(), owner.data(), count);
    require(free.rr == 113 && free.rz == 14, "Nonperiodic pressure products changed");
}

// Every copy of a prescribed node must suppress its smooth pressure gradient,
// including ghost copies used by a face on a neighbouring rank.
void check_cavity_mask(int rank, int ranks)
{
    using Stepper = NSStepper<Key, Real, mars::HexTag>;
    auto domain = make_domain<mars::HexTag>(Box(6), rank, ranks);
    Stepper s(*domain, SolverKind::Hypre, 256, 2000, 1e-10, rank, ranks);
    s.bcKind = Stepper::BCKind::Cavity;
    s.useFaceFlux = true;
    s.faceFluxRcSmoothMode = 1;
    s.pressureSolve = PressureSolveKind::DDT;
    setupNSStepper(s, .01, .001, CvfemKernelVariant::Tensor);
    const auto mask = host(s.d_isBdryNode);
    const auto x = host(domain->getNodeX());
    const auto y = host(domain->getNodeY());
    const auto z = host(domain->getNodeZ());
    require(mask.size() == x.size(), "Missing cavity wall mask");
    bool correct = true;
    for (size_t i = 0; i < mask.size(); ++i)
    {
        bool wall = std::abs(x[i] - s.xmin) < s.bboxEps || std::abs(x[i] - s.xmax) < s.bboxEps ||
                    std::abs(y[i] - s.ymin) < s.bboxEps || std::abs(y[i] - s.ymax) < s.bboxEps ||
                    std::abs(z[i] - s.zmin) < s.bboxEps || std::abs(z[i] - s.zmax) < s.bboxEps;
        if (bool(mask[i]) != wall) correct = false;
    }
    require(correct, "Cavity wall mask disagrees with the prescribed velocity nodes");
}

// A single tetrahedron gives a full four-by-four graph. The empty rank
// must still participate in the optional global sparsity checks.
void check_tet_sparsity(int rank, int ranks, bool diagnostics)
{
    const int n = (ranks > 1 && rank == ranks - 1) ? 0 : 4;
    cstone::DeviceVector<Key> nodes, offsets, incident;
    cstone::DeviceVector<int> dofs, rows(n + 1), columns(n * n), diagonal(n);
    upload<Key>({0, 1, 2, 3}, nodes);
    upload<Key>({0, 1, 2, 3, 4}, offsets);
    upload<Key>({0, 0, 0, 0}, incident);
    upload<int>({0, 1, 2, 3}, dofs);
    cudaStream_t stream;
    cudaCheckCall(cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking));
    if (diagnostics) setenv("MARS_SETUP_MEM", "1", 1);
    else unsetenv("MARS_SETUP_MEM");
    for (bool dense : {false, true})
    {
        if (dense) setenv("MARS_DDT_TET_DENSE", "1", 1);
        else unsetenv("MARS_DDT_TET_DENSE");
        for (bool fill : {false, true})
        {
            cudaCheckCall(cudaMemsetAsync(rows.data(), 0xff, (n + 1) * sizeof(int), stream));
            if (n && fill)
            {
                cudaCheckCall(cudaMemsetAsync(columns.data(), 0xff, n * n * sizeof(int), stream));
                cudaCheckCall(cudaMemsetAsync(diagonal.data(), 0xff, n * sizeof(int), stream));
            }
            const Key* c = nodes.data();
            const int nnz = mars::fem::CvfemSparsityBuilder<Key>::buildDDTSparsityTet(
                c, c + 1, c + 2, c + 3, n ? 1 : 0, n, offsets.data(), incident.data(), dofs.data(),
                n, rows.data(), fill && n ? columns.data() : nullptr, fill && n ? diagonal.data() : nullptr, stream);
            cudaCheckCall(cudaStreamSynchronize(stream));
            const auto row = host(rows);
            bool ok = nnz == n * n;
            for (int i = 0; i <= n; ++i) ok = ok && row[i] == n * i;
            if (fill)
            {
                const auto col = host(columns), diag = host(diagonal);
                for (int i = 0; i < n; ++i) ok = ok && diag[i] == i * (n + 1);
                for (int i = 0; i < n * n; ++i) ok = ok && col[i] == i % n;
            }
            require(ok, "Tet4 pressure graph differs from the single-element reference");
        }
    }
    cudaCheckCall(cudaStreamDestroy(stream));
}

int main(int argc, char** argv)
{
    MPI_Init(&argc, &argv);
    int rank, ranks;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &ranks);
    try
    {
        MPI_Comm local;
        MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, rank, MPI_INFO_NULL, &local);
        int local_rank, devices;
        MPI_Comm_rank(local, &local_rank);
        MPI_Comm_free(&local);
        cudaCheckCall(cudaGetDeviceCount(&devices));
        require(devices > 0 && argc == 2, "Expected a GPU and a check mode");
        cudaCheckCall(cudaSetDevice(local_rank % devices));
        mars::requestFullNodeHaloExchange();
        unsetenv("MARS_HYPRE_USE_DDT");
        const std::string mode(argv[1]);
        const auto DDT = PressureSolveKind::DDT, K = PressureSolveKind::K;
        if (mode == "boundary") check_boundary(rank, ranks);
        else if (mode == "tet_ddt_scs")
            check_conservation<mars::TetTag>(rank, ranks, DDT, false);
        else if (mode == "tet_ddt_source")
            check_conservation<mars::TetTag>(rank, ranks, DDT, true);
        else if (mode == "tet_k_scs")
            check_conservation<mars::TetTag>(rank, ranks, K, false);
        else if (mode == "tet_k_source")
            check_conservation<mars::TetTag>(rank, ranks, K, true);
        else if (mode == "hex_ddt_scs")
            check_conservation<mars::HexTag>(rank, ranks, DDT, false);
        else if (mode == "hex_ddt_source")
            check_conservation<mars::HexTag>(rank, ranks, DDT, true);
        else if (mode == "hex_k_scs")
            check_conservation<mars::HexTag>(rank, ranks, K, false);
        else if (mode == "hex_k_source")
            check_conservation<mars::HexTag>(rank, ranks, K, true);
        else if (mode == "duct_forward" || mode == "duct_reverse")
            check_duct(rank, ranks, mode == "duct_reverse" ? -1. : 1.);
        else if (mode == "velocity_sweep")
            check_velocity_sweep(rank, ranks);
        else if (mode == "pressure_setup_tet")
            check_pressure_setup<mars::TetTag>(rank, ranks);
        else if (mode == "pressure_setup_hex")
            check_pressure_setup<mars::HexTag>(rank, ranks);
        else if (mode == "duct_tet")
            check_steady_duct<mars::TetTag>(rank, ranks);
        else if (mode == "duct_hex")
            check_steady_duct<mars::HexTag>(rank, ranks);
        else if (mode == "duct_beta_node")
            check_duct_beta_node(rank, ranks);
        else if (mode == "first_step_tet")
            check_first_step<mars::TetTag>(rank, ranks);
        else if (mode == "first_step_hex")
            check_first_step<mars::HexTag>(rank, ranks);
        else if (mode == "cavity_tet")
            check_cavity<mars::TetTag>(rank, ranks);
        else if (mode == "cavity_hex")
            check_cavity<mars::HexTag>(rank, ranks);
        else if (mode == "failed")
            check_failed_solve(rank, ranks);
        else if (mode == "tet_graph" || mode == "tet_graph_diag")
            check_tet_sparsity(rank, ranks, mode == "tet_graph_diag");
        else if (mode == "projection_exchange")
            check_projection_exchange(rank, ranks);
        else if (mode == "cavity_mask")
        {
            check_cavity_mask(rank, ranks);
            check_boundary_terms();
        }
        else if (mode == "reject")
            check_rejections(rank, ranks);
        else
            require(false, "Unknown mode");
        cudaCheckCall(cudaDeviceSynchronize());
        if (rank == 0) std::cout << "PASS: face flux " << argv[1] << " ranks=" << ranks << "\n";
    }
    catch (const std::exception& e)
    {
        std::cerr << e.what() << "\n";
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    MPI_Finalize();
}
