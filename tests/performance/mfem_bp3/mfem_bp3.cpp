// BP3 with MFEM: the baseline for mars_marsir_bp --spec bp3 --mg --amg. Built from MFEM's
// examples/ex26p.cpp (order-refined GeometricMultigrid, partial assembly, Chebyshev
// smoothing, BoomerAMG on p = 1) and set to the same discrete problem as the MARS run:
//
// - the unit cube as ne^3 trilinear hexahedra, vertices moved by x += a sin(pi x) sin(pi y)
//   sin(pi z) (1,1,1) (a vertex-only mesh, so the elements stay trilinear);
// - H1 GLL nodal basis of degree p, q = p + 2 Gauss points per axis on every level;
// - b = A u with u = sin(pi x) sin(pi y) sin(pi z) at the nodes, zero on the boundary, so
//   the solve must return u; x starts at 0.
// - --stretch s: z divided by s after the deformation, u taken at s z, as mars_marsir_bp
//   --stretch (elements s times thinner in z than wide).
//
// Same space, quadrature and geometry, so A and b equal the MARS ones up to rounding.
// The preconditioners differ in details that are MFEM's own: Chebyshev on [0.3, 1.2]
// lmax of D^-1 A (MARS [1.1/15, 1.1] lmax), 10 power iterations (MARS 30), hypre's own
// coarsest level. The V-cycle has the same shape: degrees p -> 3 -> 1, order-2 Chebyshev
// before and after (2k+1 = 5 fine applies), BoomerAMG with --amg-cycles V-cycles (PMIS,
// ext+i, Pmax 4, theta 0.25, l1-Jacobi: MFEM's GPU defaults, also the MARS settings).
// CG stops on sqrt(<r,z>/<r0,z0>) like FCG, so compare the printed true residual
// ||B - A X|| / ||B|| (each free DoF once, the same quantity MARS prints).
//
// --rhs pde: B = M f_h instead of A u, f = -lap u = 3 pi^2 u, M the mass matrix with the same
// rule: the right-hand side of mars_marsir_bp --rhs pde, so both codes solve the same system and
// the errors (L2 at the Gauss points of the same rule, max at the nodes) measure the
// discretization.
//
// --h-levels 0..3 retains native geometric levels below p=1. Each mesh is deformed
// after refinement so the fine geometry stays unchanged; coarse forms are rediscretized.
// --audit-prefix writes small-case canonical coordinates and fine actions after timing.
// BP3_PHASE_PREFIX enables completed coarse intervals for the last solve;
// BP3_PHASE_DETAIL=1 additionally measures operators (including MFEM assembly/exchange).
//
// --amg-settings mars (default): Hypre and BoomerAMG as MARS sets them, so both codes run the
// same coarse solve: Hypre's own SpMV and SpGEMM kernels (MFEM leaves cuSPARSE's SpMV on CUDA),
// GPU-aware MPI (this Hypre build defaults to host copies), the device pool of
// fem::hypreInitializeOnce, and on the coarsest level 4 l1-Jacobi sweeps instead of a direct
// solve (cellwise::P1Amg). --amg-settings mfem: MFEM's and Hypre's defaults.
//
// The serial mesh is (ne / 2^r)^3, split into a Cartesian rank grid, then refined r times
// in parallel (each rank holds the serial mesh, so it stays at most 32^3).
//
// --solves k runs the solve k times from X = 0 and prints each time; the results reported are
// those of the last solve (MFEM allocates device memory on first use, so the first solve also
// pays for that). --profile brackets the last solve with cudaProfilerStart / Stop (nsys
// --capture-range=cudaProfilerApi).
//
// Run: mfem_bp3 --p 3 --ne 64 [--deform 0.05] [--stretch s] [--tol 1e-10] [--true-tol 1e-10] [--maxit 2000] [--pc
// mg|jacobi]
//               [--amg-cycles 3] [--amg-settings mars|mfem] [--rhs discrete|pde] [--reps 20] [--solves 1] [--profile]
//               [--device cuda]
//               [--no-gpu-aware-mpi]

#include "mfem.hpp"
#include "phase_operators.hpp"
#include "h_transfer.hpp"
#include <fstream>
#include <iomanip>
#ifdef MFEM_USE_CUDA
#include <cuda_profiler_api.h>
#endif

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <vector>

using namespace mfem;

namespace {

double g_deform = 0.05, g_stretch = 1.0;

void deform(const Vector& x, Vector& y)
{
    const double bump = g_deform * std::sin(M_PI * x(0)) * std::sin(M_PI * x(1)) * std::sin(M_PI * x(2));
    y.SetSize(3);
    for (int d = 0; d < 3; ++d) y(d) = x(d) + bump;
    y(2) /= g_stretch;
}

double exact(const Vector& x)
{
    return std::sin(M_PI * x(0)) * std::sin(M_PI * x(1)) * std::sin(M_PI * x(2) * g_stretch);
}

// Gauss-Legendre with p + 2 points per axis: exact to order 2 (p + 2) - 1.
const IntegrationRule& rule(int p) { return IntRules.Get(Geometry::CUBE, 2 * (p + 2) - 1); }

using bp3_measure::sync_device;
using bp3_measure::TimedAmg;
using bp3_measure::TimedOperator;
using bp3_measure::TimedSmoother;

// ex26p's DiffusionMultigrid with the BP3 rule on every level, FULL assembly on the
// coarse level (on the device) and BoomerAMG alone as the coarse solve.
class Bp3Multigrid : public GeometricMultigrid
{
public:
    Bp3Multigrid(ParFiniteElementSpaceHierarchy& fespaces, Array<int>& ess_bdr, int cheb_order, int amg_cycles,
                 bool mars_amg)
        : GeometricMultigrid(fespaces, ess_bdr)
    {
        ParFiniteElementSpace& coarse = fespaces.GetFESpaceAtLevel(0);
        form(coarse, AssemblyLevel::FULL);
        // FULL assembly returns a new matrix owned by the handle (ex26p's HypreParMatrix&
        // overload would leave a dangling reference); take it over.
        OperatorPtr matrix(Operator::Hypre_ParCSR);
        bfs[0]->FormSystemMatrix(*essentialTrueDofs[0], matrix);
        matrix.SetOperatorOwner(false);
        coarse_matrix_ = matrix.As<HypreParMatrix>();
        const bool measure = std::getenv("BP3_PHASE_PREFIX") != nullptr;
        const bool detail = measure && std::getenv("BP3_PHASE_DETAIL") &&
                            !std::strcmp(std::getenv("BP3_PHASE_DETAIL"), "1");
        amg_ = measure ? new TimedAmg(*coarse_matrix_) : new HypreBoomerAMG(*coarse_matrix_);
        amg_->SetPrintLevel(0);
        amg_->SetMaxIter(amg_cycles);
        if (mars_amg) {
            const HYPRE_Solver s = *amg_;
            HYPRE_BoomerAMGSetRelaxOrder(s, 0);
            HYPRE_BoomerAMGSetMaxCoarseSize(s, 9);
            HYPRE_BoomerAMGSetCycleRelaxType(s, 18, 3);
            HYPRE_BoomerAMGSetCycleNumSweeps(s, 4, 3);
        }
        // BoomerAMG sets up on its first Mult; do it here so the setup time holds it.
        Vector zero(coarse.GetTrueVSize()), out(coarse.GetTrueVSize());
        zero.UseDevice(true);
        out.UseDevice(true);
        zero = 0.0;
        amg_->Setup(zero, out);
        AddLevel(coarse_matrix_, amg_, true, true);

        for (int level = 1; level < fespaces.GetNumLevels(); ++level) {
            ParFiniteElementSpace& fes = fespaces.GetFESpaceAtLevel(level);
            const Array<int>& ess = *essentialTrueDofs[level];
            form(fes, AssemblyLevel::PARTIAL);
            OperatorPtr op;
            op.SetType(Operator::ANY_TYPE);
            bfs.Last()->FormSystemMatrix(ess, op);
            op.SetOperatorOwner(false);
            Vector diag(fes.GetTrueVSize());
            bfs.Last()->AssembleDiagonal(diag);
            Operator* action = detail ? new TimedOperator(op.Ptr()) : op.Ptr();
            Solver* smoother =
                new OperatorChebyshevSmoother(*action, diag, ess, cheb_order, fes.GetParMesh()->GetComm());
            AddLevel(action, detail ? new TimedSmoother(smoother) : smoother, true, true);
        }
    }

    void Mult(const Vector& b, Vector& x) const override
    {
        bp3_phase::Scope phase(bp3_phase::Cycle, true, true);
        GeometricMultigrid::Mult(b, x);
    }

private:
    void form(ParFiniteElementSpace& fes, AssemblyLevel level)
    {
        auto* f = new ParBilinearForm(&fes);
        f->SetAssemblyLevel(level);
        if (level == AssemblyLevel::FULL) f->EnableSparseMatrixSorting(Device::IsEnabled());
        auto* integ = new DiffusionIntegrator(one_);
        integ->SetIntRule(&rule(fes.GetMaxElementOrder()));
        f->AddDomainIntegrator(integ);
        f->Assemble();
        bfs.Append(f);
    }

    ConstantCoefficient one_{1.0};
    HypreParMatrix* coarse_matrix_ = nullptr;   // owned by the Multigrid (AddLevel)
    HypreBoomerAMG* amg_ = nullptr;             // owned by the Multigrid (AddLevel)
};

// sqrt(<r,z>/<r0,z0>) after each iteration (CG passes <r,z> itself), as MARS prints it.
class History : public IterativeSolverMonitor
{
public:
    void MonitorResidual(int it, real_t norm, const Vector&, bool final) override
    {
        if (final) return;
        if (it == 0) {
            nom0_ = norm;
            rel.clear();
        } else {
            rel.push_back(std::sqrt(norm / nom0_));
        }
    }
    std::vector<double> rel;

private:
    double nom0_ = 1.0;
};

double all_max(double v)
{
    MPI_Allreduce(MPI_IN_PLACE, &v, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    return v;
}

}  // namespace

static int run_bp3(int argc, char* argv[])
{
    const int rank = Mpi::WorldRank(), ranks = Mpi::WorldSize();
    const bool root = rank == 0;
    Hypre::Init();

    int h_levels             = 0;
    const char* h_transfer = "assembled";
    const char* audit_prefix = "";
    const char* mesh_prefix = "";
    int p = 3, ne = 32, maxit = 2000, cheb_order = 2, amg_cycles = 3, reps = 20, solves = 1;
    bool profile = false;
    double tol = 1e-10, true_tol = 1e-10, backward_tol = 1e-14;
    const char* gate = "relative";
    const char* pc = "mg";
    const char* amg_settings = "mars";
    const char* rhs = "discrete";
    const char* device_config = "cuda";
    bool gpu_aware_mpi = true;
    OptionsParser args(argc, argv);
    args.AddOption(&mesh_prefix, "-mesh", "--mesh-prefix", "Rank-local MFEM mesh prefix produced by mfem_partition.");
    args.AddOption(&h_transfer, "-ht", "--h-transfer", "Geometric transfer: assembled (device-capable) or native (reference).");
    args.AddOption(&h_levels, "-hl", "--h-levels", "Native rediscretized geometric levels below p=1 (0..3).");
    args.AddOption(&audit_prefix, "-audit", "--audit-prefix",
                   "Small-case canonical fine-system audit output (ne <= 16).");
    args.AddOption(&p, "-p", "--p", "Degree of the finest level: 1, 3 or 7.");
    args.AddOption(&ne, "-ne", "--ne", "Elements per axis.");
    args.AddOption(&g_deform, "-a", "--deform", "Amplitude of the vertex deformation.");
    args.AddOption(&g_stretch, "-st", "--stretch", "z divided by this after the deformation (at least 1).");
    args.AddOption(&tol, "-t", "--tol", "CG relative tolerance on sqrt(<r,z>).");
    args.AddOption(&true_tol, "-tt", "--true-tol", "PASS needs the true relative residual at or below this.");
    args.AddOption(&gate, "-gate", "--gate", "relative (--true-tol) or backward (--backward-tol) PASS criterion.");
    args.AddOption(&backward_tol, "-bt", "--backward-tol",
                   "With --gate backward, PASS needs ||b - A x|| / (||A|| ||x|| + ||b||) at or below this.");
    args.AddOption(&maxit, "-it", "--maxit", "CG iteration limit.");
    args.AddOption(&pc, "-pc", "--pc", "Preconditioner: mg (V-cycle) or jacobi.");
    args.AddOption(&cheb_order, "-cheb", "--cheb-order", "Chebyshev order on each multigrid level.");
    args.AddOption(&amg_cycles, "-amg", "--amg-cycles", "BoomerAMG V-cycles per coarse solve.");
    args.AddOption(&amg_settings, "-amgs", "--amg-settings", "Hypre and BoomerAMG settings: mars or mfem.");
    args.AddOption(&rhs, "-rhs", "--rhs", "Right-hand side: discrete (A u) or pde (M f_h).");
    args.AddOption(&reps, "-reps", "--reps", "Operator applications to time.");
    args.AddOption(&solves, "-s", "--solves", "Solves to run; the last is reported.");
    args.AddOption(&profile, "-prof", "--profile", "-no-prof", "--no-profile",
                   "cudaProfilerStart / Stop around the last solve.");
    args.AddOption(&device_config, "-d", "--device", "MFEM device configuration.");
    args.AddOption(&gpu_aware_mpi, "-gam", "--gpu-aware-mpi", "-no-gam", "--no-gpu-aware-mpi",
                   "Pass device buffers to MPI.");
    args.Parse();
    const bool imported = *mesh_prefix != 0;
    const bool mg = !std::strcmp(pc, "mg");
    const bool mars_amg = !std::strcmp(amg_settings, "mars");
    const bool pde = !std::strcmp(rhs, "pde");
    const bool assembled_transfer = !std::strcmp(h_transfer, "assembled");
    if ((!assembled_transfer && std::strcmp(h_transfer, "native")) || !args.Good() || (p != 1 && p != 3 && p != 7) || (!mg && std::strcmp(pc, "jacobi")) || solves < 1 ||
        (!mars_amg && std::strcmp(amg_settings, "mfem")) || (!pde && std::strcmp(rhs, "discrete")) ||
        !(g_stretch >= 1.0) || (pde && g_stretch != 1.0) || h_levels < 0 || h_levels > 3 || ne < 1 ||
        ne % (1 << std::max(0, std::min(3, h_levels))) ||
        (h_levels && (ne / (1 << std::max(0, std::min(3, h_levels))) < 2 || !mg)) || (*audit_prefix && !imported && ne > 16) ||
        (imported && (h_levels || pde || g_deform != 0.0 || g_stretch != 1.0)) ||
        (std::strcmp(gate, "relative") && std::strcmp(gate, "backward")) || !(backward_tol > 0.0))
    {
        if (root) args.PrintUsage(std::cout);
        return 1;
    }

    if (mars_amg) {
        // Before Hypre's first device allocation (the pool size).
        HYPRE_SetSpMVUseVendor(0);
        HYPRE_SetSpGemmUseVendor(0);
        HYPRE_SetGpuAwareMPI(1);
        int max_bin = 0;
        while ((size_t(2) << max_bin) <= (size_t(128) << 20)) ++max_bin;
        HYPRE_SetGPUMemoryPoolSize(2, 1, max_bin, size_t(2048) << 20);
    }

    // One GPU per rank, by the rank's index on its node.
    int local = 0;
    {
        MPI_Comm node;
        MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, rank, MPI_INFO_NULL, &node);
        MPI_Comm_rank(node, &local);
        MPI_Comm_free(&node);
    }
    int gpus = 1;
#ifdef MFEM_USE_CUDA
    gpus = std::max(1, CuGetDeviceCount());
#endif
    Device device(device_config, local % gpus);
    if (gpu_aware_mpi) Device::SetGPUAwareMPI(true);
    if (root) device.Print();

    // Prefer a small serial seed while keeping equal rank boxes when the fine grid allows it.
    int r = 0;
    while (!imported && (ne >> r) > 32 && (ne >> r) % 2 == 0) ++r;
    r             = std::max(r, h_levels);
    int dims[3] = {0, 0, 0};
    MPI_Dims_create(ranks, 3, dims);
    auto fits_rank_grid = [&](int cells) {
        return cells % dims[0] == 0 && cells % dims[1] == 0 && cells % dims[2] == 0;
    };
    const bool equal_boxes = !imported && fits_rank_grid(ne >> h_levels);
    while (equal_boxes && r > h_levels && !fits_rank_grid(ne >> r)) --r;
    const int ne0 = ne >> r;
    if (!imported && (ne0 < dims[0] || ne0 < dims[1] || ne0 < dims[2])) {
        if (root) printf("serial mesh %d^3 has fewer elements per axis than ranks (%d x %d x %d)\n", ne0, dims[0],
                         dims[1], dims[2]);
        return 1;
    }

    MPI_Barrier(MPI_COMM_WORLD);
    tic_toc.Clear();
    tic_toc.Start();
    std::unique_ptr<ParMesh> pmesh;
    if (imported) {
        std::ifstream metadata(std::string(mesh_prefix) + ".parts");
        int expected_ranks = 0;
        long long expected_elements = 0;
        metadata >> expected_ranks >> expected_elements;
        std::ifstream input(MakeParFilename(mesh_prefix, rank));
        int valid = metadata && input && expected_ranks == ranks && expected_elements > 0;
        MPI_Allreduce(MPI_IN_PLACE, &valid, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
        if (!valid) {
            if (root) std::fprintf(stderr, "Missing mesh part or wrong partition count\n");
            return 1;
        }
        pmesh.reset(new ParMesh(MPI_COMM_WORLD, input, false, 1, false));
        valid = pmesh->Dimension() == 3 && pmesh->SpaceDimension() == 3 && !pmesh->GetNodes() &&
                pmesh->CheckElementOrientation(false) == 0;
        for (int e = 0; e < pmesh->GetNE(); ++e)
            valid = valid && pmesh->GetElementBaseGeometry(e) == Geometry::CUBE;
        long long elements = pmesh->GetNE();
        MPI_Allreduce(MPI_IN_PLACE, &elements, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
        valid = valid && elements == expected_elements && (!*audit_prefix || elements <= 4096);
        MPI_Allreduce(MPI_IN_PLACE, &valid, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
        if (!valid) {
            if (root) std::fprintf(stderr, "Imported mesh must be oriented trilinear Hex8; audit limited to 4096 cells\n");
            return 1;
        }
    } else {
        Mesh serial = Mesh::MakeCartesian3D(ne0, ne0, ne0, Element::HEXAHEDRON, 1.0, 1.0, 1.0, false);
        // Partition by element centers before the deformation, so each rank owns a box.
        std::unique_ptr<int[]> part(serial.CartesianPartitioning(dims));
        pmesh.reset(new ParMesh(MPI_COMM_WORLD, serial, part.get()));
    }
    for (int l = 0; l < r - h_levels; ++l)
        pmesh->UniformRefinement();
    if (!h_levels && !imported) pmesh->Transform(deform);

    // Degrees 1 [-> 3] [-> 7]; the hierarchy owns the mesh and the spaces.
    std::vector<std::unique_ptr<FiniteElementCollection>> collections;
    collections.emplace_back(new H1_FECollection(1, 3));
    auto* coarse_fes = new ParFiniteElementSpace(pmesh.get(), collections.back().get());
    ParFiniteElementSpaceHierarchy fespaces(pmesh.release(), coarse_fes, true, true);
    for (int l = 0; l < h_levels; ++l) {
        if (assembled_transfer)
            bp3_transfer::add_assembled_level(fespaces);
        else
            fespaces.AddUniformlyRefinedLevel();
    }
    // Refining warped coarse cells would change the final BP3 problem.
    if (h_levels)
        for (int l = 0; l <= h_levels; ++l)
            fespaces.GetFESpaceAtLevel(l).GetParMesh()->Transform(deform);
    if (root && !imported)
        printf("MFEM h levels: %d; coarse operators: native rediscretization; fine cells/axis %d; h-transfer %s\n",
               h_levels, ne, h_levels ? h_transfer : "unused");
    for (int deg : {3, 7}) {
        if (deg > p) break;
        collections.emplace_back(new H1_FECollection(deg, 3));
        fespaces.AddOrderRefinedLevel(collections.back().get());
    }
    ParFiniteElementSpace& fes = fespaces.GetFinestFESpace();
    const HYPRE_BigInt unique = fes.GlobalTrueVSize();

    if (equal_boxes) {
        const int local = fes.GetParMesh()->GetNE();
        int lo, hi;
        MPI_Allreduce(&local, &lo, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
        MPI_Allreduce(&local, &hi, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
        if (root) printf("Fine elements per rank: min %d max %d\n", lo, hi);
        if (lo != hi || (long long)lo * ranks != (long long)ne * ne * ne) return 1;
    }
    long long global_elements = fes.GetParMesh()->GetNE();
    MPI_Allreduce(MPI_IN_PLACE, &global_elements, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
    int max_boundary = fes.GetParMesh()->bdr_attributes.Size() ? fes.GetParMesh()->bdr_attributes.Max() : 0;
    MPI_Allreduce(MPI_IN_PLACE, &max_boundary, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if (!max_boundary) { if (root) std::fprintf(stderr, "No physical Dirichlet boundary\n"); return 1; }
    Array<int> ess_bdr(max_boundary);
    ess_bdr = 1;
    Array<int> ess;
    fes.GetEssentialTrueDofs(ess_bdr, ess);

    // The finest operator with the boundary rows eliminated, and the preconditioner.
    std::unique_ptr<Bp3Multigrid> multigrid;
    std::unique_ptr<ParBilinearForm> fine_form;
    std::unique_ptr<OperatorJacobiSmoother> jacobi;
    ConstantCoefficient one(1.0);
    OperatorPtr fine_op;
    Operator* A = nullptr;
    Solver* M = nullptr;
    if (mg) {
        multigrid.reset(new Bp3Multigrid(fespaces, ess_bdr, cheb_order, amg_cycles, mars_amg));
        multigrid->SetCycleType(Multigrid::CycleType::VCYCLE, 1, 1);
        A = multigrid->GetOperatorAtFinestLevel();
        M = multigrid.get();
    } else {
        fine_form.reset(new ParBilinearForm(&fes));
        fine_form->SetAssemblyLevel(AssemblyLevel::PARTIAL);
        auto* integ = new DiffusionIntegrator(one);
        integ->SetIntRule(&rule(p));
        fine_form->AddDomainIntegrator(integ);
        fine_form->Assemble();
        fine_op.SetType(Operator::ANY_TYPE);
        fine_form->FormSystemMatrix(ess, fine_op);
        A = fine_op.Ptr();
        Vector diag(fes.GetTrueVSize());
        fine_form->AssembleDiagonal(diag);
        jacobi.reset(new OperatorJacobiSmoother(diag, ess));
        M = jacobi.get();
    }
    MFEM_DEVICE_SYNC;
    MPI_Barrier(MPI_COMM_WORLD);
    tic_toc.Stop();
    const double setup_ms = all_max(tic_toc.RealTime() * 1e3);

    // u at the nodes (the trilinear image of the GLL points), exactly zero on the boundary.
    ParGridFunction ugf(&fes);
    FunctionCoefficient u_coef(exact);
    ugf.ProjectCoefficient(u_coef);
    const int n = fes.GetTrueVSize();
    Vector U(n), B(n), X(n), Y(n);
    U.UseDevice(true);
    B.UseDevice(true);
    X.UseDevice(true);
    Y.UseDevice(true);
    ugf.GetTrueDofs(U);
    U.SetSubVector(ess, 0.0);
    A->Mult(U, B);
    std::unique_ptr<ParBilinearForm> mass_form;
    OperatorPtr mass;
    if (pde) {
        mass_form.reset(new ParBilinearForm(&fes));
        mass_form->SetAssemblyLevel(AssemblyLevel::PARTIAL);
        auto* integ = new MassIntegrator(one);
        integ->SetIntRule(&rule(p));
        mass_form->AddDomainIntegrator(integ);
        mass_form->Assemble();
        Array<int> none;
        mass.SetType(Operator::ANY_TYPE);
        mass_form->FormSystemMatrix(none, mass);
        Y = U;
        Y *= 3.0 * M_PI * M_PI;
        mass->Mult(Y, B);
        B.SetSubVector(ess, 0.0);   // the constrained rows return X = B there
    }
    X = 0.0;

    CGSolver cg(MPI_COMM_WORLD);
    cg.SetRelTol(tol);
    cg.SetAbsTol(0.0);
    cg.SetMaxIter(maxit);
    cg.SetPrintLevel(IterativeSolver::PrintLevel().None());
    cg.SetOperator(*A);
    cg.SetPreconditioner(*M);
    History history;
    cg.SetMonitor(history);
    std::vector<double> solve_times;
    for (int k = 0; k < solves; ++k) {
        const bool last = k + 1 == solves;
        X = 0.0;
        MFEM_DEVICE_SYNC;
        MPI_Barrier(MPI_COMM_WORLD);
#ifdef MFEM_USE_CUDA
        if (last && profile) cudaProfilerStart();
#endif
        if (last) bp3_phase::begin(sync_device);
        tic_toc.Clear();
        tic_toc.Start();
        cg.Mult(B, X);
        MFEM_DEVICE_SYNC;
        tic_toc.Stop();
        if (last) bp3_phase::end();
#ifdef MFEM_USE_CUDA
        if (last && profile) cudaProfilerStop();
#endif
        solve_times.push_back(all_max(tic_toc.RealTime() * 1e3));
        if (last) bp3_phase::write();
    }
    const double solve_ms = solve_times.back();
    const int iterations = cg.GetNumIterations();

    // True residual over the true DoFs (boundary rows: B = X = 0 there).
    A->Mult(X, Y);
    Y -= B;
    Y.Neg();
    const double rr = InnerProduct(MPI_COMM_WORLD, Y, Y), bb = InnerProduct(MPI_COMM_WORLD, B, B);
    const double true_rel = std::sqrt(rr / bb);
    // Normwise backward error, defined as in mars_marsir_bp.cu: ||A|| from power steps on the
    // operator restricted to the free true DoFs (a lower bound, so never an underestimate).
    constexpr int kNormSteps = 50;
    double x_norm = 0.0, a_norm = 1.0;
    {
        Vector V(n), W(n);
        V.UseDevice(true);
        V = X;
        V.SetSubVector(ess, 0.0);
        x_norm = std::sqrt(InnerProduct(MPI_COMM_WORLD, V, V));
        W.UseDevice(true);
        V.Randomize(1);
        for (int k = 0; k <= kNormSteps; ++k) {
            V.SetSubVector(ess, 0.0);
            const double norm = std::sqrt(InnerProduct(MPI_COMM_WORLD, V, V));
            if (k > 0) a_norm = norm;   // ||A v|| for the unit v of the previous step
            if (norm == 0.0) { a_norm = 0.0; break; }
            if (k == kNormSteps) break;
            V *= 1.0 / norm;
            A->Mult(V, W);
            V = W;
        }
    }
    const double backward = std::sqrt(rr) / (a_norm * x_norm + std::sqrt(bb));
    Y = X;
    Y -= U;
    const double err = GlobalLpNorm(infinity(), Y.Normlinf(), MPI_COMM_WORLD);
    const double umax = GlobalLpNorm(infinity(), U.Normlinf(), MPI_COMM_WORLD);
    double l2_err = 0.0;
    if (pde) {
        const IntegrationRule* irs[Geometry::NumGeom] = {};
        irs[Geometry::CUBE] = &rule(p);
        ParGridFunction xgf(&fes), zero(&fes);
        xgf.SetFromTrueDofs(X);
        zero = 0.0;
        l2_err = xgf.ComputeL2Error(u_coef, irs) / zero.ComputeL2Error(u_coef, irs);
    }

    // The assembled operator: E-vector gather, element kernel, scatter, the shared-DoF exchange.
    A->Mult(U, Y);
    MFEM_DEVICE_SYNC;
    MPI_Barrier(MPI_COMM_WORLD);
    tic_toc.Clear();
    tic_toc.Start();
    for (int i = 0; i < reps; ++i) A->Mult(U, Y);
    MFEM_DEVICE_SYNC;
    tic_toc.Stop();
    const double op_ms = all_max(tic_toc.RealTime() * 1e3 / reps);

    const bool backward_gate = !std::strcmp(gate, "backward");
    const bool accurate = backward_gate ? std::isfinite(backward) && backward <= backward_tol
                                        : std::isfinite(true_rel) && true_rel <= true_tol;
    const bool pass = cg.GetConverged() && accurate && (pde || err <= 1e-8 * umax);
    if (root) {
        if (imported)
            printf("MFEM %s imported BP3, p=%d, q=%d, %lld elements, %lld unique DoFs; rank-local input\n",
                   MFEM_VERSION_STRING, p, p + 2, global_elements, (long long)unique);
        else printf("MFEM %s BP3, p=%d, q=%d, %d^3 elements (%lld), %lld unique DoFs, deform %.3f\n", MFEM_VERSION_STRING,
               p, p + 2, ne, (long long)ne * ne * ne, (long long)unique, g_deform);
        if (g_stretch != 1.0)
            printf("  z divided by %g: elements %g times thinner in z than wide\n", g_stretch, g_stretch);
        if (imported) printf("  %d ranks, imported mesh unchanged, GPU-aware MPI %s\n", ranks, gpu_aware_mpi ? "on" : "off");
        else printf("  %d ranks (%d x %d x %d), serial mesh %d^3 refined %d times, GPU-aware MPI %s\n", ranks, dims[0],
               dims[1], dims[2], ne0, r, gpu_aware_mpi ? "on" : "off");
        if (mg)
            printf("  multigrid p=%d%s%s, Chebyshev order %d V(1,1), coarse BoomerAMG x%d; setup %.1f ms\n", p,
                   p == 7 ? " -> 3" : "", p > 1 ? " -> 1" : "", cheb_order, amg_cycles, setup_ms);
        else
            printf("  Jacobi; setup %.1f ms\n", setup_ms);
        printf("  Hypre: %s\n", mars_amg ? "MARS's settings (SpMV and SpGEMM hypre, GPU-aware MPI, pool 128 MiB "
                                            "blocks / 2 GiB; coarsest level 4 l1-Jacobi sweeps)"
                                          : "MFEM's and Hypre's defaults");
        printf("  CG + %s: %d iterations, sqrt(<r,z>/<r0,z0>) = %.3e, true residual %.3e\n", mg ? "V-cycle" : "Jacobi",
               iterations, cg.GetFinalRelNorm(), true_rel);
        if (!cg.GetConverged()) printf("  CG did not reach tol %.1e in %d iterations\n", tol, maxit);
        printf("  backward error %.3e = ||b - A x|| / (||A|| ||x|| + ||b||); ||A|| %.6e (%d power steps), ||x|| %.6e, "
               "||b|| %.6e; gate %s\n",
               backward, a_norm, kNormSteps, x_norm, std::sqrt(bb), gate);
        if (!accurate && backward_gate) printf("  backward error above --backward-tol %.1e\n", backward_tol);
        if (!accurate && !backward_gate) printf("  true residual above --true-tol %.1e\n", true_tol);
        for (int k : {1, 5, 10, 20, 50, 100})
            if (k <= (int)history.rel.size()) printf("  it %3d  %.6e\n", k, history.rel[k - 1]);
        if (pde)
            printf("  right-hand side M f_h, f = 3 pi^2 u: L2 error %.3e (relative), at the nodes max |x - u| / "
                   "max |u| = %.3e  %s\n",
                   l2_err, err / umax, pass ? "PASS" : "FAIL");
        else
            printf("  max |x - u| / max |u| = %.3e  %s\n", err / umax, pass ? "PASS" : "FAIL");
        printf("  operator     %8.3f ms  %6.2f GDoF/s unique  (%s)\n", op_ms, unique / (op_ms * 1e6),
               mg && p == 1 ? "assembled matrix, HypreParMatrix" : "partial assembly, the assembled operator");
        if (solves > 1) {
            printf("  solves");
            for (double t : solve_times) printf(" %.1f", t);
            printf(" ms (the last is reported)\n");
        }
        printf("  CG iteration %8.3f ms  (solve %.1f ms, + setup %.0f ms)\n", iterations ? solve_ms / iterations : 0.0,
               solve_ms, setup_ms);
    }
    if (*audit_prefix)
    {
        Vector coord[3], probe(n), action(n);
        probe.UseDevice(true);
        action.UseDevice(true);
        for (int d = 0; d < 3; ++d)
        {
            FunctionCoefficient coordinate([d](const Vector& x) { return x(d); });
            ugf.ProjectCoefficient(coordinate);
            ugf.GetTrueDofs(coord[d]);
        }
        FunctionCoefficient test([](const Vector& x) { return std::cos(2 * x(0) + x(1)) * std::sin(3 * x(2) + .4); });
        ugf.ProjectCoefficient(test);
        ugf.GetTrueDofs(probe);
        probe.SetSubVector(ess, 0.0);
        A->Mult(probe, action);
        std::vector<int> boundary(n, 0);
        for (int i = 0; i < ess.Size(); ++i)
            boundary[ess[i]] = 1;
        const double* c[3] = {coord[0].HostRead(), coord[1].HostRead(), coord[2].HostRead()};
        const double *u = U.HostRead(), *b = B.HostRead(), *v = probe.HostRead(), *av = action.HostRead(),
                     *x = X.HostRead();
        std::ofstream file(std::string(audit_prefix) + "-rank" + std::to_string(rank) + ".txt");
        file << std::setprecision(17);
        for (int i = 0; i < n; ++i)
            file << c[0][i] << ' ' << c[1][i] << ' ' << c[2][i] << ' ' << boundary[i] << ' ' << u[i] << ' ' << b[i]
                 << ' ' << v[i] << ' ' << av[i] << ' ' << x[i] << '\n';
        file.close();
        if (!file) MPI_Abort(MPI_COMM_WORLD, 94);
    }
    return pass ? 0 : 1;
}

int main(int argc, char* argv[])
{
    Mpi::Init(argc, argv);
    const int status = run_bp3(argc, argv);
    // Destroy solver objects before MPI, and finish MPI before process-exit GPU cleanup.
    Hypre::Finalize();
    Mpi::Finalize();
    return status;
}
