#pragma once
//
// Incompressible Navier-Stokes Chorin projection solver, header-only.
//
// Extracted from mars_amr_ns_projection.cu so multiple drivers (cavity,
// channel, TGV with periodic BCs) can share one solver. This is a verbatim
// lossless extraction: the cavity/channel driver behavior is preserved
// bit-for-bit. The Periodic BCKind, runNsStep split into sub-steps, and
// removeMean integration land in follow-up commits.
//
// Per timestep (current monolithic runNsStep):
//   1) PREDICTOR        (explicit advection + grad p, halo exchange)
//   2) IMPLICIT DIFFUSION (3 CG/Hypre solves for u,v,w)
//   3) PRESSURE POISSON   (K-path or DDT-path; pin removes constant mode)
//   4) CORRECTOR        (project velocity, update pressure)
//   5) DIVERGENCE DIAG  (per-step max |div u| for monitoring)
//
// BCKind: Cavity | Channel (the Periodic mode lands in a follow-up).
//
// Note on namespacing: kernels and helpers live at file scope (no enclosing
// namespace) to preserve the original symbol names. Drivers that include
// this header get the same global symbols they had pre-refactor.
//

#include "mars.hpp"
#include "backend/distributed/unstructured/domain.hpp"
#include "backend/distributed/unstructured/fem/mars_fem.hpp"
#include "backend/distributed/unstructured/fem/mars_cvfem_assembler.hpp"
#include "backend/distributed/unstructured/fem/mars_cvfem_utils.hpp"
#include "backend/distributed/unstructured/fem/mars_element_traits.hpp"
#include "backend/distributed/unstructured/fem/mars_hex_geometry.hpp"
#include "backend/distributed/unstructured/fem/mars_cvfem_tet_area.hpp"
#include "backend/distributed/unstructured/fem/mars_cvfem_tet_assembler.hpp"
#include "backend/distributed/unstructured/fem/mars_sparsity_builder.hpp"
#include "backend/distributed/unstructured/fem/mars_perf_counters.hpp"
#include "backend/distributed/unstructured/fem/mars_sparse_matrix.hpp"
#include "backend/distributed/unstructured/fem/mars_outlet_flux.hpp"
#include "backend/distributed/unstructured/fem/mars_periodic_bc.hpp"
#include "backend/distributed/unstructured/solvers/mars_cg_solver.hpp"
#include "backend/distributed/unstructured/solvers/mars_solver_profile.hpp"
#include "backend/distributed/unstructured/utils/mars_gpu_reduce.hpp"
#ifdef MARS_ENABLE_HYPRE
#include "backend/distributed/unstructured/solvers/mars_hypre_pcg_solver.hpp"
#include "backend/distributed/unstructured/solvers/mars_hypre_gmres_solver.hpp"
#endif
#include "backend/distributed/unstructured/amr/mars_amr.hpp"

#include <thrust/device_vector.h>
#include <thrust/host_vector.h>
#include <thrust/reduce.h>
#include <thrust/transform.h>
#include <thrust/extrema.h>
#include <thrust/functional.h>
#include <thrust/sort.h>
#include <thrust/count.h>
#include <thrust/fill.h>
#include <thrust/system/cuda/execution_policy.h>

#include <memory>
#include <array>
#include <mpi.h>
#include <iomanip>
#include <chrono>
#include <cmath>
#include <limits>
#include <algorithm>
#include <vector>
#include <string>
#include <cstdlib>
#include <iostream>
#include <sstream>
#include <stdexcept>

using namespace mars;
using namespace mars::fem;
using namespace mars::amr;

// Sync on lap so wall-clock reflects all-rank work, not rank-0's stragglers.
// Also live-prints each phase on rank 0 so long setup phases on large meshes
// (e.g. 15M-hex wing) show progress in real time instead of a silent block
// before the final summary.
struct PhaseTimer
{
    using clk = std::chrono::high_resolution_clock;
    clk::time_point t0;
    std::vector<std::pair<std::string, float>> phases;
    bool sync;
    int  liveRank = -1;       // rank that should print laps live (-1 = no live print)

    explicit PhaseTimer(bool sync_ = true) : sync(sync_) { reset(); }
    explicit PhaseTimer(bool sync_, int liveRank_) : sync(sync_), liveRank(liveRank_) { reset(); }

    void reset()
    {
        if (sync) { cudaDeviceSynchronize(); MPI_Barrier(MPI_COMM_WORLD); }
        t0 = clk::now();
    }

    void lap(const std::string& name)
    {
        if (sync) { cudaDeviceSynchronize(); MPI_Barrier(MPI_COMM_WORLD); }
        auto t1 = clk::now();
        float ms = std::chrono::duration<float, std::milli>(t1 - t0).count();
        phases.emplace_back(name, ms);
        if (sync) setupMemProbe("after " + name);  // MARS_SETUP_MEM=1
        t0 = t1;
        int worldRank = 0;
        if (liveRank >= 0)
        {
            MPI_Comm_rank(MPI_COMM_WORLD, &worldRank);
            if (worldRank == liveRank)
            {
                std::cout << "  [lap] " << std::left << std::setw(36) << name
                          << std::right << std::fixed << std::setprecision(2)
                          << std::setw(12) << ms << " ms\n" << std::flush;
            }
        }
    }

    void report(int rank, const std::string& header)
    {
        if (rank != 0) return;
        std::cout << "  [" << header << "] phase breakdown:\n";
        float total = 0;
        for (auto& [n, ms] : phases) total += ms;
        for (auto& [n, ms] : phases)
        {
            std::cout << "    " << std::left << std::setw(36) << n
                      << std::right << std::fixed << std::setprecision(2)
                      << std::setw(10) << ms << " ms ("
                      << std::setw(5) << std::setprecision(1)
                      << (100.0f * ms / std::max(total, 1e-3f)) << "%)\n";
        }
        std::cout << "    " << std::left << std::setw(36) << "TOTAL"
                  << std::right << std::fixed << std::setprecision(2)
                  << std::setw(10) << total << " ms\n";
    }
};

// =============================================================================
// BC infrastructure: per-component velocity Dirichlet flags + per-node target
// values for the lid-driven cavity; pressure pin DOF id for the Poisson solve.
// =============================================================================

// Cavity BC: u=1 on top face (z=z_max), q=0 on the other 5 faces; v=w=0 on all
// 6 faces. Sets a per-node boundary mask AND per-node target values for each
// velocity component. The boundary mask is computed in DOF order (only owned
// DOFs need it; ghosts inherit through halo exchange of velocity).
//
// We compute per-NODE target values so the predictor/corrector can simply
// overwrite owned-boundary node slots; the implicit diffusion solve then
// inherits the same values via the lift-off RHS.
template<typename RealType>
__global__ void markCavityBCKernel(const RealType* nodeX,
                                   const RealType* nodeY,
                                   const RealType* nodeZ,
                                   const uint8_t* ownership,
                                   const int* nodeToDof,
                                   uint8_t* isBdryDof,        // size numOwnedDofs
                                   RealType* uTarget,         // size nodeCount
                                   RealType* vTarget,
                                   RealType* wTarget,
                                   size_t numNodes,
                                   RealType xmin, RealType xmax,
                                   RealType ymin, RealType ymax,
                                   RealType zmin, RealType zmax,
                                   RealType eps,
                                   RealType lidU,
                                   int numOwnedDofs)
{
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= numNodes) return;

    RealType x = nodeX[i], y = nodeY[i], z = nodeZ[i];
    bool onBdry = (fabs(x - xmin) < eps || fabs(x - xmax) < eps ||
                   fabs(y - ymin) < eps || fabs(y - ymax) < eps ||
                   fabs(z - zmin) < eps || fabs(z - zmax) < eps);
    bool onTop  = (fabs(z - zmax) < eps);
    // Pure-Dirichlet for velocity: only set targets on the actual boundary.
    // Interior nodes' targets are unused (overwritten by the solve).
    if (onBdry)
    {
        uTarget[i] = onTop ? lidU : RealType(0);
        vTarget[i] = RealType(0);
        wTarget[i] = RealType(0);
    }
    else
    {
        // Initialize interior to 0 so the predictor/corrector overwrite logic
        // doesn't read stale memory if the array happened to alias.
        uTarget[i] = RealType(0);
        vTarget[i] = RealType(0);
        wTarget[i] = RealType(0);
    }

    if (ownership[i] != 1) return;
    int dof = nodeToDof[i];
    if (dof < 0 || dof >= numOwnedDofs) return;
    isBdryDof[dof] = onBdry ? 1 : 0;
}

// Channel flow BC marker.
//   Velocity:
//     Inflow face (x = xmin):  Dirichlet u = Uinf, v = w = 0
//     Outflow face (x = xmax): natural homogeneous-Neumann (do nothing — not
//                              marked in isBdryDof)
//     Tunnel walls (y=ymin/ymax, z=zmin/zmax): Dirichlet no-slip u = v = w = 0
//   Pressure: handled separately by markChannelPressureBCKernel (Dirichlet
//   p = 0 on the entire outflow face). The corner-pin used by the cavity
//   setup is skipped in channel mode — pinning a single corner fights the
//   natural inflow-to-outflow pressure gradient and a free null space lets
//   y-z symmetric modes grow.
template<typename RealType>
__global__ void markChannelBCKernel(const RealType* nodeX,
                                    const RealType* nodeY,
                                    const RealType* nodeZ,
                                    const uint8_t* ownership,
                                    const int* nodeToDof,
                                    uint8_t* isBdryDof,
                                    RealType* uTarget,
                                    RealType* vTarget,
                                    RealType* wTarget,
                                    size_t numNodes,
                                    RealType xmin, RealType xmax,
                                    RealType ymin, RealType ymax,
                                    RealType zmin, RealType zmax,
                                    RealType eps,
                                    RealType Uinf,
                                    int numOwnedDofs)
{
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= numNodes) return;

    RealType x = nodeX[i], y = nodeY[i], z = nodeZ[i];
    bool onInflow = (fabs(x - xmin) < eps);
    bool onWall   = (fabs(y - ymin) < eps || fabs(y - ymax) < eps ||
                     fabs(z - zmin) < eps || fabs(z - zmax) < eps);
    // Outflow (x=xmax) deliberately excluded from onBdry so the natural BC
    // (zero-grad / weak Neumann) applies through the matrix.
    bool onBdry = onInflow || onWall;

    if (onBdry)
    {
        uTarget[i] = onInflow ? Uinf : RealType(0);
        vTarget[i] = RealType(0);
        wTarget[i] = RealType(0);
    }
    else
    {
        uTarget[i] = RealType(0);
        vTarget[i] = RealType(0);
        wTarget[i] = RealType(0);
    }

    if (ownership[i] != 1) return;
    int dof = nodeToDof[i];
    if (dof < 0 || dof >= numOwnedDofs) return;
    isBdryDof[dof] = onBdry ? 1 : 0;
}

// Channel pressure BC marker. Flags every owned node on the outflow face
// (x = xmax) as a pressure-Dirichlet DOF. The pressure-matrix rows for those
// DOFs become identity (row=0, diag=1) and the pressure RHS rows are zeroed
// (target value = 0) so phi[outflow] = 0 exactly. This replaces the
// single-point pin used by cavity and removes the null space without
// fighting the natural channel pressure gradient.
template<typename RealType>
__global__ void markChannelPressureBCKernel(const RealType* nodeX,
                                            const uint8_t* ownership,
                                            const int* nodeToDof,
                                            uint8_t* isPressureBdryDof,
                                            size_t numNodes,
                                            RealType xmax,
                                            RealType eps,
                                            int numOwnedDofs)
{
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= numNodes) return;
    if (ownership[i] != 1) return;
    int dof = nodeToDof[i];
    if (dof < 0 || dof >= numOwnedDofs) return;
    bool onOutflow = fabs(nodeX[i] - xmax) < eps;
    isPressureBdryDof[dof] = onOutflow ? 1 : 0;
}

// Mark the single pressure-pin DOF. A pure-Dirichlet velocity problem leaves
// the pressure Poisson rank-deficient by one (constant mode). Pinning ONE node
// removes the singularity at minimal cost; we pick the lowest-rank node closest
// to (xmin, ymin, zmin) so the choice is deterministic across runs.
//
// Approach: each rank finds its own closest owned DOF to the corner, ties
// broken by lowest local DOF id. A single MPI_MINLOC then chooses the global
// winner (which rank holds the pin), and that rank flips the bit. Returns the
// winning rank in pinRankOut (only meaningful on rank 0).
template<typename RealType>
__global__ void findPressurePinCandidateKernel(const RealType* nodeX,
                                               const RealType* nodeY,
                                               const RealType* nodeZ,
                                               const uint8_t* ownership,
                                               const int* nodeToDof,
                                               RealType* d2PerDof,
                                               int* dofIdPerDof,
                                               size_t numNodes,
                                               int numOwnedDofs,
                                               RealType xPin, RealType yPin, RealType zPin)
{
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= numNodes) return;
    if (ownership[i] != 1) return;
    int dof = nodeToDof[i];
    if (dof < 0 || dof >= numOwnedDofs) return;
    RealType dx = nodeX[i] - xPin;
    RealType dy = nodeY[i] - yPin;
    RealType dz = nodeZ[i] - zPin;
    d2PerDof[dof]    = dx * dx + dy * dy + dz * dz;
    dofIdPerDof[dof] = dof;
}

// Pressure pin: row=0, diag=1, RHS=0 on the chosen DOF (and only on the rank
// that owns it). All other rows have natural Neumann (no row touched).
template<typename RealType>
__global__ void enforcePinRowMatrixKernel(int pinDof,
                                          const int* rowPtr,
                                          const int* colInd,
                                          const int* diagPtr,
                                          RealType* values)
{
    int t = blockIdx.x * blockDim.x + threadIdx.x;
    if (t != 0) return;
    if (pinDof < 0) return;
    for (int j = rowPtr[pinDof]; j < rowPtr[pinDof + 1]; ++j)
        values[j] = RealType(0);
    int dp = diagPtr[pinDof];
    if (dp >= 0) values[dp] = RealType(1);
}

// Pin enforcement that PRESERVES the diagonal magnitude: zero the row's
// off-diagonals, keep A[pin,pin] at its assembled value (do NOT force it to
// 1). The DDT operator has tiny diagonals (~0.04-0.14); forcing the pin row
// to 1.0 makes it 10-25x its neighbors -- CG tolerates that spike, but
// BoomerAMG's strength-of-connection coarsening degrades and Hypre setup
// returns generic error 1. Keeping the native diagonal removes the spike so
// AMG sees a uniformly-scaled SPD row. Pin value = 0, so RHS needs no lift.
template<typename RealType>
__global__ void enforcePinRowKeepDiagKernel(int pinDof,
                                            const int* rowPtr,
                                            const int* colInd,
                                            const int* diagPtr,
                                            RealType* values)
{
    int t = blockIdx.x * blockDim.x + threadIdx.x;
    if (t != 0) return;
    if (pinDof < 0) return;
    int dp = diagPtr[pinDof];
    for (int j = rowPtr[pinDof]; j < rowPtr[pinDof + 1]; ++j)
        if (j != dp) values[j] = RealType(0);
    // Leave values[dp] as assembled. If the diagonal is somehow absent or
    // non-positive, fall back to 1 so the row stays well-posed.
    if (dp < 0) return;
    if (!(values[dp] > RealType(0))) values[dp] = RealType(1);
}

// Pin every OWNED row of an assembled CSR whose diagonal is below `thresh` to an
// identity row (off-diagonals zeroed, diagonal set to `diagVal`). The degenerate
// passage/sliver cells give the assembled DDT operator near-zero diagonals ->
// near-zero eigenvalues -> A^-1 amplifies by ~1e6 -> a CONVERGED solve returns a
// physically-huge phi (|phi| ~ 1e6*|b|) that blows up the corrector. Pinning
// those rows to identity removes the near-zero eigenvalues so phi is physical.
// Returns nothing; count is done separately. diagVal should match the bulk
// diagonal scale so the pinned rows don't themselves become an AMG spike.
template<typename RealType>
__global__ void pinTinyDiagonalRowsKernel(const int* rowPtr, const int* colInd,
                                          const int* diagPtr, RealType* values,
                                          uint8_t* isPressureBdryDof,
                                          RealType thresh, RealType diagVal,
                                          int numOwnedDofs, int* pinnedCount)
{
    int r = blockIdx.x * blockDim.x + threadIdx.x;
    if (r >= numOwnedDofs) return;
    int dp = diagPtr[r];
    if (dp < 0) return;
    RealType d = values[dp];
    // Already a BC/pin row, or healthy diagonal -> leave it.
    if (isPressureBdryDof && isPressureBdryDof[r]) return;
    if (d >= thresh) return;
    // Degenerate row: make it identity AND mark it in the pressure mask so the
    // per-step RHS enforce zeros b there (a pinned identity row needs b=0).
    for (int j = rowPtr[r]; j < rowPtr[r + 1]; ++j)
        values[j] = (j == dp) ? diagVal : RealType(0);
    if (isPressureBdryDof) isPressureBdryDof[r] = 1;
    atomicAdd(pinnedCount, 1);
}

// Read the diagonal value of one row into a single-element device buffer.
// Used to capture the pump pin's NATIVE diagonal before BC enforcement
// overwrites it, so it can be restored afterwards (keeps AMG-friendly scaling).
template<typename RealType>
__global__ void readRowDiagonalKernel(int row, const int* diagPtr,
                                      const RealType* values, RealType* out)
{
    if (blockIdx.x * blockDim.x + threadIdx.x != 0) return;
    if (row < 0) { *out = RealType(0); return; }
    int dp = diagPtr[row];
    *out = (dp >= 0) ? values[dp] : RealType(0);
}

// Write a given value into the diagonal of one row (off-diagonals untouched).
// Restores the pump pin's native diagonal after the whole-face BC kernel forced
// it to 1.0, removing the conditioning spike that breaks BoomerAMG coarsening.
template<typename RealType>
__global__ void setRowDiagonalKernel(int row, const int* diagPtr,
                                     RealType* values, RealType val)
{
    if (blockIdx.x * blockDim.x + threadIdx.x != 0) return;
    if (row < 0) return;
    int dp = diagPtr[row];
    if (dp >= 0) values[dp] = val;
}

// Zero RHS at the pin (called every step before the pressure solve).
template<typename RealType>
__global__ void enforcePinRhsKernel(int pinDof, RealType* rhs)
{
    int t = blockIdx.x * blockDim.x + threadIdx.x;
    if (t != 0) return;
    if (pinDof >= 0) rhs[pinDof] = RealType(0);
}

// Symmetric pin: zero column pinDof in every owned row i != pinDof. The row
// kernel (enforcePinRowMatrixKernel) zeroes the pin's row + sets its diagonal
// to 1, but the original off-diagonal couplings A[i, pinDof] in OTHER rows
// remain, leaving the matrix non-symmetric. Hypre BoomerAMG's coarsening
// heuristic assumes near-symmetry and degrades on a one-sided pin (suspected
// contributor to the cube16 DDT+Hypre divergence). Pin value = 0, so no RHS
// lift is needed: we simply zero the column entries.
//
// One thread per owned row. Each row holds at most one column equal to pinDof
// (CSR rows have unique columns), so a linear scan + direct write (no atomic)
// is correct.
template<typename RealType>
__global__ void enforcePinColMatrixKernel(int pinDof,
                                          const int* rowPtr,
                                          const int* colInd,
                                          RealType* values,
                                          int numOwnedRows)
{
    int row = blockIdx.x * blockDim.x + threadIdx.x;
    if (row >= numOwnedRows) return;
    if (pinDof < 0) return;
    if (row == pinDof) return;  // row kernel already handled this row
    int rs = rowPtr[row];
    int re = rowPtr[row + 1];
    for (int j = rs; j < re; ++j)
    {
        if (colInd[j] == pinDof)
        {
            values[j] = RealType(0);
            return;
        }
    }
}

// Multi-DOF symmetric Dirichlet (channel outflow, pump outlet). For every
// owned non-Dirichlet row, zero every column whose dof is flagged in the
// boundary mask. Pin value = 0, no RHS lift.
template<typename RealType>
__global__ void enforceBcColMatrixKernel(const uint8_t* isBoundaryDof,
                                         const int* rowPtr,
                                         const int* colInd,
                                         RealType* values,
                                         int numOwnedRows)
{
    int row = blockIdx.x * blockDim.x + threadIdx.x;
    if (row >= numOwnedRows) return;
    if (isBoundaryDof[row]) return;  // already an identity row
    int rs = rowPtr[row];
    int re = rowPtr[row + 1];
    for (int j = rs; j < re; ++j)
    {
        int c = colInd[j];
        if (c >= 0 && c < numOwnedRows && isBoundaryDof[c])
            values[j] = RealType(0);
    }
}

// Zero RHS at every Dirichlet-pressure DOF (channel outflow face). Each
// thread handles one owned DOF.
template<typename RealType>
__global__ void enforcePressureBcRhsKernel(const uint8_t* isPressureBdryDof,
                                           RealType* rhs,
                                           int numDofs)
{
    int dof = blockIdx.x * blockDim.x + threadIdx.x;
    if (dof >= numDofs) return;
    if (isPressureBdryDof[dof]) rhs[dof] = RealType(0);
}

// FIX B (pump --pump-dp>0): instead of pinning the phi increment to 0 at the
// inlet/outlet faces (rhs=0, which freezes p^{n+1}=p^n and never lets the
// interior relax into the inlet->outlet gradient), clamp the SOLVED pressure to
// the target. The masked row is an identity row (out=phi), so setting
// rhs=target-p^n makes the solve return phi=target-p^n -> p^{n+1}=p^n+phi=target
// EXACTLY. This is a steady clamp to a constant, NOT an additive ramp, so the
// head stays bounded at dP/0 while the interior relaxes around it.
template<typename RealType>
__global__ void enforcePressureBcRhsLiftKernel(const uint8_t* isPressureBdryDof,
                                               const RealType* targetDof,
                                               const RealType* p,
                                               const int* dofToNode,
                                               RealType* rhs, int numDofs)
{
    int dof = blockIdx.x * blockDim.x + threadIdx.x;
    if (dof >= numDofs) return;
    if (!isPressureBdryDof[dof]) return;
    int node = dofToNode[dof];
    RealType pn = (node >= 0) ? p[node] : RealType(0);
    rhs[dof] = targetDof[dof] - pn;
}

// FIX-B #2 (totalPressure / negative-feedback dynamic head). Overlay on the ramped
// inlet target: p_target = p0 - 0.5*rho*u_in^2 on INFLOW only, u_in = -(u.n_hat)>=0
// (n OUTWARD via inlet areaVec -> inflow => u.n<0). As inflow accelerates the target
// DROPS, weakening the drive -> the flow SETTLES instead of running away. baseDof
// already holds ramp*pumpDp (inlet) / 0 (outlet); outlet nodes have zero inlet
// areaVec -> pass through to p0 unchanged. dofToNode maps the owned BC DOF to its
// node for u + areaVec. In-place safe (baseDof == targetDof, one elem per thread).
template<typename RealType>
__global__ void applyTotalPressureHeadKernel(const uint8_t* isPressureBdryDof,
                                             const RealType* baseDof,
                                             const int* dofToNode,
                                             const RealType* u, const RealType* v, const RealType* w,
                                             const RealType* aInX, const RealType* aInY, const RealType* aInZ,
                                             RealType rho,
                                             RealType* targetDof, int numDofs)
{
    int dof = blockIdx.x * blockDim.x + threadIdx.x;
    if (dof >= numDofs) return;
    if (!isPressureBdryDof[dof]) return;
    int node = dofToNode[dof];
    RealType p0 = baseDof[dof];
    if (node < 0) { targetDof[dof] = p0; return; }
    RealType ax = aInX[node], ay = aInY[node], az = aInZ[node];
    RealType a2 = ax*ax + ay*ay + az*az;
    if (a2 <= RealType(0)) { targetDof[dof] = p0; return; }   // outlet/non-inlet
    RealType inv = rsqrt(a2);
    RealType un  = (u[node]*ax + v[node]*ay + w[node]*az) * inv;
    RealType uIn = (un < RealType(0)) ? -un : RealType(0);
    targetDof[dof] = p0 - RealType(0.5) * rho * uIn * uIn;
}

// Build a per-NODE pressure-Dirichlet mask from the existing per-DOF mask +
// optional single-pin DOF. Each owned node maps its dof through the existing
// boundary flag; ghost nodes get 0 (filled by halo exchange later).
template<typename RealType>
__global__ void buildPressureBdryNodeMaskKernel(const int* nodeToDof,
                                                const uint8_t* ownership,
                                                const uint8_t* isPressureBdryDof, // may be null
                                                int pinDof,                       // -1 if no pin
                                                uint8_t* isPressureBdryNode,
                                                size_t numNodes,
                                                int numOwnedDofs)
{
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= numNodes) return;
    isPressureBdryNode[i] = 0;
    if (ownership[i] != 1) return;
    int dof = nodeToDof[i];
    if (dof < 0 || dof >= numOwnedDofs) return;
    bool isPin  = (pinDof >= 0 && dof == pinDof);
    bool isMask = (isPressureBdryDof != nullptr && isPressureBdryDof[dof] != 0);
    isPressureBdryNode[i] = (isPin || isMask) ? uint8_t(1) : uint8_t(0);
}

// Symmetric column-zero for the assembled DDT CSR, using the per-NODE
// pressure-Dirichlet mask (halo-exchanged so ghosts see the owner's flag).
// For every owned row whose own node is NOT pressure-Dirichlet, scan its CSR
// neighbors; for any neighbor (local DOF c) whose corresponding LOCAL NODE is
// flagged Dirichlet, zero values[j]. This eliminates pin/mask couplings on
// EVERY rank (including ghost-copies of the pin on non-owning ranks), which
// is necessary for BoomerAMG to see a globally symmetric operator.
//
// Maps a column local DOF c back to a local node by walking the nodeToDof
// inverse via a precomputed dofToNode array (passed in as dofToNode[c]).
template<typename RealType>
__global__ void enforceBcColMatrixKernelByNode(const uint8_t* isPressureBdryNode,
                                               const int* nodeToDof,
                                               const int* dofToNode,
                                               int numTotalDofs,
                                               const int* rowPtr,
                                               const int* colInd,
                                               RealType* values,
                                               int numOwnedRows)
{
    int row = blockIdx.x * blockDim.x + threadIdx.x;
    if (row >= numOwnedRows) return;
    // Skip if THIS row is itself Dirichlet (already an identity row).
    int rowNode = dofToNode[row];
    if (rowNode >= 0 && isPressureBdryNode[rowNode]) return;
    int rs = rowPtr[row];
    int re = rowPtr[row + 1];
    for (int j = rs; j < re; ++j)
    {
        int c = colInd[j];
        if (c < 0 || c >= numTotalDofs) continue;
        int cnode = dofToNode[c];
        if (cnode >= 0 && isPressureBdryNode[cnode])
            values[j] = RealType(0);
    }
}

// FIX 2: compute the Dirichlet lift for the velocity RHS, reading the INTACT
// matrix (call this BEFORE the col-zero so the K[row,col] entries are still
// present). For each non-Dirichlet owned row:
//   lift[row] = sum_col K[row,col] * qTarget[colNode]   over boundary cols
// The per-step velocity RHS then subtracts lift[row], which is the standard
// Dirichlet lift-off that preserves the boundary target's momentum on interior
// neighbors after those columns are zeroed. qTarget is per-NODE (nodeCount-sized);
// colNode = dofToNode[c]. Pure accumulator -- does NOT modify values -- so it can
// run once per component (u,v,w) over the same intact matrix before a single
// plain col-zero pass. Wall targets are 0 (no lift); only the inlet target lifts.
template<typename RealType>
__global__ void computeBcColLiftKernelByNode(const uint8_t* isPressureBdryNode,
                                            const int* dofToNode,
                                            int numTotalDofs,
                                            const int* rowPtr,
                                            const int* colInd,
                                            const RealType* values,
                                            const RealType* qTarget,
                                            RealType* liftOut,
                                            int numOwnedRows)
{
    int row = blockIdx.x * blockDim.x + threadIdx.x;
    if (row >= numOwnedRows) return;
    liftOut[row] = RealType(0);
    int rowNode = dofToNode[row];
    if (rowNode >= 0 && isPressureBdryNode[rowNode]) return;
    int rs = rowPtr[row];
    int re = rowPtr[row + 1];
    RealType lift = RealType(0);
    for (int j = rs; j < re; ++j)
    {
        int c = colInd[j];
        if (c < 0 || c >= numTotalDofs) continue;
        int cnode = dofToNode[c];
        if (cnode >= 0 && isPressureBdryNode[cnode])
            lift += values[j] * qTarget[cnode];
    }
    liftOut[row] = lift;
}

// Build the inverse map: dofToNode[d] = local node that has nodeToDof[node] = d.
// One thread per node. Multiple nodes can never share a DOF (in non-periodic
// modes), so this is a simple scatter.
__global__ void buildDofToNodeKernel(const int* nodeToDof,
                                     int* dofToNode,
                                     int numTotalDofs,
                                     size_t numNodes)
{
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= numNodes) return;
    int dof = nodeToDof[i];
    if (dof >= 0 && dof < numTotalDofs) dofToNode[dof] = static_cast<int>(i);
}

// Velocity Dirichlet: zero the rows of boundary DOFs and put 1 on the diagonal.
// Applied ONCE to the (M/dt + nu K) matrix so all three components inherit the
// same row structure. Per-component target values are pushed through the RHS.
template<typename RealType>
__global__ void enforceBcMatrixKernel(const uint8_t* isBoundaryDof,
                                      const int* rowPtr,
                                      const int* colInd,
                                      const int* diagPtr,
                                      RealType* values,
                                      int numDofs)
{
    int dof = blockIdx.x * blockDim.x + threadIdx.x;
    if (dof >= numDofs || !isBoundaryDof[dof]) return;
    for (int j = rowPtr[dof]; j < rowPtr[dof + 1]; ++j)
        values[j] = RealType(0);
    int dp = diagPtr[dof];
    if (dp >= 0) values[dp] = RealType(1);
}

// Path-B helper: mark owned slave DOFs of cross-rank periodic pairs in a
// per-owned-DOF boolean mask. One thread per send-list entry. Writes are
// race-free because each slave node maps to a distinct owned DOF.
__global__ void markPeriodicXRSlaveDofKernel(const int* d_sendOwnedSlaveNodeIds,
                                             const int* d_nodeToDof,
                                             int numSendIds,
                                             int numOwnedDofs,
                                             uint8_t* d_mask)
{
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= numSendIds) return;
    int node = d_sendOwnedSlaveNodeIds[i];
    int dof  = d_nodeToDof[node];
    if (dof >= 0 && dof < numOwnedDofs) d_mask[dof] = 1;
}

// Path-B helper: zero the implicit-diffusion RHS at cross-rank slave DOFs so
// the Dirichlet-identity slave row solves trivially to x[slave] = 0. The
// post-solve crossRankPeriodicBroadcastDof then overwrites x[slave] with
// x[master_owned_D] via MPI.
template<typename RealType>
__global__ void zeroDofAtCrossRankSlavesKernel(const int* d_sendOwnedSlaveNodeIds,
                                               const int* d_nodeToDof,
                                               int numSendIds,
                                               int numOwnedDofs,
                                               RealType* b)
{
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= numSendIds) return;
    int node = d_sendOwnedSlaveNodeIds[i];
    int dof  = d_nodeToDof[node];
    if (dof >= 0 && dof < numOwnedDofs) b[dof] = RealType(0);
}

// Lift-off velocity Dirichlet on the RHS: rhs[dof] = qTarget[node(dof)] for
// owned boundary nodes. Combined with the matrix BC above, this implements
// q[boundary] = qTarget exactly.
template<typename RealType>
__global__ void enforceBcRhsFromTargetKernel(const uint8_t* isBoundaryDof,
                                             const RealType* qTarget,
                                             const int* nodeToDof,
                                             const uint8_t* ownership,
                                             RealType* rhs,
                                             size_t numNodes,
                                             int numOwnedDofs)
{
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= numNodes) return;
    if (ownership[i] != 1) return;
    int dof = nodeToDof[i];
    if (dof < 0 || dof >= numOwnedDofs) return;
    if (isBoundaryDof[dof]) rhs[dof] = qTarget[i];
}

// =============================================================================
// Lumped mass: per-node + reverse-halo pattern (same as B.2/B.3/B.4). Single
// element-volume scatter feeds both the diffusion matrix (added to its diag as
// M/dt) and the per-step predictor/corrector normalization. V_node matches the
// per-node scatter used by gradient/divergence so the projection step is
// algebraically consistent across operators.
// =============================================================================

// Element-tag dispatch for the SCS (sub-control-surface) left/right node indices.
// Hex uses d_hexLRSCV[24] (mars_cvfem_utils.hpp), tet uses d_tetLRSCV[12]
// (mars_element_traits.hpp). Both are __constant__ int arrays laid out [L,R,...].
template<typename ElementTag>
__device__ __forceinline__ void scsLR(int ip, int& L, int& R)
{
    if constexpr (std::is_same_v<ElementTag, HexTag>) { L = d_hexLRSCV[ip * 2]; R = d_hexLRSCV[ip * 2 + 1]; }
    else { L = d_tetLRSCV[ip * 2]; R = d_tetLRSCV[ip * 2 + 1]; }
}

// Opt-in Nalu-Wind-style VMS pressure stabilization (separate from Rhie-Chow).
// Included here, AFTER scsLR + the `using namespace mars/mars::fem` above, so the
// kernel sees scsLR<>, Tet4CVFEM, ElemTraits. Off by default (s.useVMSStab).
#include "backend/distributed/unstructured/fem/mars_vms_pressure_stab.hpp"

// Opt-in FEM-consistent weak-form projection pair (divergence + adjoint
// gradient) for the K-path pressure solve. Same inclusion contract as the VMS
// header above. Off by default (s.useFemProjection).
#include "backend/distributed/unstructured/fem/mars_fem_projection.hpp"

// Opt-in projection on a stored face flux (s.useFaceFlux): the flux, the nodal gradient G and
// the self-check against the assembled K. Same inclusion contract as the two headers above.
#include "backend/distributed/unstructured/fem/mars_face_flux.hpp"

// Host-side connectivity pointer gather. Returns NodesPerElem device pointers
// from the connectivity tuple so launch sites can dispatch on element type
// without spelling std::get<7> for tet (which has only 4 columns).
template<typename ElementTag, typename KeyType, typename ConnTuple>
inline std::array<const KeyType*, ElemTraits<ElementTag>::NodesPerElem> connPtrs(const ConnTuple& d_conn)
{
    std::array<const KeyType*, ElemTraits<ElementTag>::NodesPerElem> p{};
    if constexpr (std::is_same_v<ElementTag, HexTag>) {
        p = { std::get<0>(d_conn).data(), std::get<1>(d_conn).data(), std::get<2>(d_conn).data(), std::get<3>(d_conn).data(),
              std::get<4>(d_conn).data(), std::get<5>(d_conn).data(), std::get<6>(d_conn).data(), std::get<7>(d_conn).data() };
    } else {
        p = { std::get<0>(d_conn).data(), std::get<1>(d_conn).data(), std::get<2>(d_conn).data(), std::get<3>(d_conn).data() };
    }
    return p;
}

template<typename KeyType, typename RealType, typename ElementTag = HexTag>
__global__ void computeLumpedMassPerNodeKernel(const KeyType* c0, const KeyType* c1,
                                               const KeyType* c2, const KeyType* c3,
                                               const KeyType* c4, const KeyType* c5,
                                               const KeyType* c6, const KeyType* c7,
                                               const RealType* nodeX,
                                               const RealType* nodeY,
                                               const RealType* nodeZ,
                                               RealType* massNode,
                                               size_t startElem,
                                               size_t numLocal)
{
    size_t k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= numLocal) return;
    size_t e = startElem + k;
    constexpr int NPE = ElemTraits<ElementTag>::NodesPerElem;
    const KeyType* cc[8] = {c0, c1, c2, c3, c4, c5, c6, c7};
    KeyType n[NPE];
    for (int i = 0; i < NPE; ++i) n[i] = cc[i][e];

    RealType x[NPE], y[NPE], z[NPE];
    for (int i = 0; i < NPE; ++i)
    {
        x[i] = nodeX[n[i]];
        y[i] = nodeY[n[i]];
        z[i] = nodeZ[n[i]];
    }
    // Scatter to all corners (owned + ghost). The dispatcher passes only the
    // OWNED element range; ghost-slot contributions are then folded back to the
    // true owner by reverseExchangeNodeHaloAdd. (For cross-rank periodic pairs,
    // slave and master have DISTINCT SFC keys -- reverse-halo can't bridge them
    // automatically; a periodic-pair MPI exchange is required after this step.)
    if constexpr (std::is_same_v<ElementTag, HexTag>)
    {
        // Hex: each corner gets its sub-control volume (exact for any trilinear hex,
        // not only for axis-aligned boxes).
        RealType corner[8][3];
        for (int i = 0; i < 8; ++i)
        {
            corner[i][0] = x[i];
            corner[i][1] = y[i];
            corner[i][2] = z[i];
        }
        for (int i = 0; i < 8; ++i) atomicAdd(&massNode[n[i]], hexSubVolume(corner, i));
    }
    else
    {
        // Tet: true cell volume V = |det[e1 e2 e3]| / 6, split equally to 4 nodes.
        RealType e1[3] = {x[1] - x[0], y[1] - y[0], z[1] - z[0]};
        RealType e2[3] = {x[2] - x[0], y[2] - y[0], z[2] - z[0]};
        RealType e3[3] = {x[3] - x[0], y[3] - y[0], z[3] - z[0]};
        RealType det = e1[0] * (e2[1] * e3[2] - e2[2] * e3[1])
                     - e1[1] * (e2[0] * e3[2] - e2[2] * e3[0])
                     + e1[2] * (e2[0] * e3[1] - e2[1] * e3[0]);
        RealType V = fabs(det) / RealType(6);
        RealType contrib = V / RealType(4);
        for (int i = 0; i < 4; ++i) atomicAdd(&massNode[n[i]], contrib);
    }
}

// Owned-node mass slots -> per-DOF mass array (post reverse halo). atomicAdd
// because multiple nodes may map to the same DOF under periodic collapse
// (slave + master both index the master DOF); plain assignment would race.
template<typename RealType>
__global__ void gatherOwnedNodeMassToDofKernel(const RealType* massNode,
                                               const int* nodeToDof,
                                               const uint8_t* ownership,
                                               RealType* massDof,
                                               size_t numNodes,
                                               int numOwnedDofs)
{
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= numNodes) return;
    if (ownership[i] != 1) return;
    int dof = nodeToDof[i];
    if (dof < 0 || dof >= numOwnedDofs) return;
    atomicAdd(&massDof[dof], massNode[i]);
}

// Add M[i]/dt onto the diagonal of (nu K). Runs once at setup, before BC enforce.
template<typename RealType>
__global__ void addLumpedMassDiagonalKernel(const RealType* mass,
                                            const int* diagPtr,
                                            RealType invDt,
                                            RealType* values,
                                            int numOwnedDofs)
{
    int dof = blockIdx.x * blockDim.x + threadIdx.x;
    if (dof >= numOwnedDofs) return;
    int dp = diagPtr[dof];
    if (dp >= 0) values[dp] += mass[dof] * invDt;
}

// Same as above but SKIP Dirichlet DOFs. Their diagonal was overwritten to 1 by
// the BC enforcement (row=0, diag=1), so it no longer holds mass*coef -- patching
// it would corrupt the identity row. Used to re-scale the diffusion mass diagonal
// when adaptive-CFL dt changes (interior rows only).
template<typename RealType>
__global__ void addLumpedMassDiagonalInteriorKernel(const RealType* mass,
                                                     const int* diagPtr,
                                                     const uint8_t* isBdryDof,
                                                     RealType invDt,
                                                     RealType* values,
                                                     int numOwnedDofs)
{
    int dof = blockIdx.x * blockDim.x + threadIdx.x;
    if (dof >= numOwnedDofs) return;
    if (isBdryDof[dof]) return;
    int dp = diagPtr[dof];
    if (dp >= 0) values[dp] += mass[dof] * invDt;
}

// O(1)-per-row diagonal extraction using the precomputed d_diagPtr indirection.
// Cached at setup once (after BC enforcement + optional MARS_DDT_DIAG_SHIFT)
// and reused as the Jacobi preconditioner in solvePressureDDT every CG iter.
// Floor by 1e-30 so the 1/diag step in jacobiPrecondKernel cannot divide by
// zero on a (pathological) empty/zero-diag row.
template<typename RealType>
__global__ void extractDiagByDiagPtrKernel(const int* diagPtr,
                                           const RealType* values,
                                           RealType* diag,
                                           int numOwnedDofs)
{
    int dof = blockIdx.x * blockDim.x + threadIdx.x;
    if (dof >= numOwnedDofs) return;
    int dp = diagPtr[dof];
    RealType d = (dp >= 0) ? values[dp] : RealType(0);
    // Defensive: a non-positive diagonal would break Jacobi. Floor to keep CG
    // robust without changing the SpMV (we only divide r by this).
    if (!(d > RealType(1e-30))) d = RealType(1);
    diag[dof] = d;
}

// Symmetric-Jacobi scaling of the assembled FEM-Gram pressure operator A_fem.
// Three small kernels: (1) build the per-OWNED-DOF inverse-sqrt diagonal
// invSqrt_r = 1/sqrt(diag_r); (2) scatter it onto a per-NODE array so columns
// (which can reference GHOST DOFs after halo exchange) can read the owner's
// value via dofToNode; (3) scale the CSR values in place A_hat[r,c] =
// invSqrt_r * A_fem[r,c] * invSqrt_c. b_hat / x un-scaling reuse (1) directly.

// invSqrt_r = (diag_r > 0) ? 1/sqrt(diag_r) : 1. Guard non-positive diag (must
// not happen post-pin, but keep the scaling identity-safe if it does).
template<typename RealType>
__global__ void buildInvSqrtDiagKernel(const int* diagPtr,
                                       const RealType* values,
                                       RealType* invSqrtDiag,
                                       int numOwnedDofs)
{
    int dof = blockIdx.x * blockDim.x + threadIdx.x;
    if (dof >= numOwnedDofs) return;
    int dp = diagPtr[dof];
    RealType d = (dp >= 0) ? values[dp] : RealType(0);
    invSqrtDiag[dof] = (d > RealType(0)) ? RealType(1) / sqrt(d) : RealType(1);
}

// Scatter the per-OWNED-DOF invSqrt onto a per-NODE array (ghost slots get 1,
// later overwritten by the owner's value via exchangeNodeHalo). This is the
// node-indexed companion the column scaling needs: a column DOF c can be a
// GHOST (>= numOwnedDofs) whose owner lives on another rank, and only the
// node-indexed array carries the owner's invSqrt to this rank.
template<typename RealType>
__global__ void scatterInvSqrtToNodeKernel(const RealType* invSqrtDiag,
                                           const int* nodeToDof,
                                           const uint8_t* ownership,
                                           RealType* invSqrtNode,
                                           size_t numNodes,
                                           int numOwnedDofs)
{
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= numNodes) return;
    invSqrtNode[i] = RealType(1);
    if (ownership[i] != 1) return;
    int dof = nodeToDof[i];
    if (dof < 0 || dof >= numOwnedDofs) return;
    invSqrtNode[i] = invSqrtDiag[dof];
}

// In-place symmetric scaling A_hat[r,c] = invSqrt_r * A_fem[r,c] * invSqrt_c
// over OWNED rows. Row r's factor comes from the per-DOF array; column c's
// factor comes from the per-NODE array (indexed via dofToNode[c]) so cross-rank
// GHOST columns read the owner's invSqrt (filled by exchangeNodeHalo). On a
// single rank every column DOF is owned, so dofToNode[c] resolves to an owned
// node carrying the exact invSqrt -- the halo path degenerates to the per-DOF
// array and the result is identical. After this pass the diagonal is exactly 1
// (invSqrt_r * diag_r * invSqrt_r = 1).
template<typename RealType>
__global__ void scaleFemGramSymmetricKernel(const RealType* invSqrtDiag,
                                            const RealType* invSqrtNode,
                                            const int* dofToNode,
                                            int numTotalDofs,
                                            const int* rowPtr,
                                            const int* colInd,
                                            RealType* values,
                                            int numOwnedRows)
{
    int row = blockIdx.x * blockDim.x + threadIdx.x;
    if (row >= numOwnedRows) return;
    RealType sr = invSqrtDiag[row];
    int rs = rowPtr[row];
    int re = rowPtr[row + 1];
    for (int j = rs; j < re; ++j)
    {
        int c = colInd[j];
        if (c < 0 || c >= numTotalDofs) continue;
        int cnode = dofToNode[c];
        RealType sc = (cnode >= 0) ? invSqrtNode[cnode] : RealType(1);
        values[j] = sr * values[j] * sc;
    }
}

// Scale a per-OWNED-DOF vector elementwise by invSqrt: b_hat[r] = invSqrt_r*b[r]
// (RHS scaling) and x[r] = invSqrt_r*y[r] (solution un-scaling) share this one
// kernel -- the same D^-1/2 factor maps b->b_hat and y->x.
template<typename RealType>
__global__ void applyInvSqrtScaleKernel(const RealType* invSqrtDiag,
                                        RealType* vec,
                                        int numOwnedDofs)
{
    int dof = blockIdx.x * blockDim.x + threadIdx.x;
    if (dof >= numOwnedDofs) return;
    vec[dof] = invSqrtDiag[dof] * vec[dof];
}

// Matrix-free Jacobi diagonal for the tet D M^-1 D^T pressure operator.
// The assembled DDT matrix (and extractDiagByDiagPtrKernel above) is hex-only,
// so tet has no diagonal to precondition with -> CG stalls. This builds the
// diagonal directly from the same SCS area vectors and node lumped mass the
// matrix-free applyDDTPerNode uses.
//
// Derivation (verified against the 3 operator steps): set phi = e_i and keep
// each face's own self-term. For SCS face f=(L,R) with area A_f, applyDivT
// scatters dp=0.5*(p_L-p_R) * A_f to BOTH endpoints (same sign), normalize
// scales by 1/M, and computeDivergence forms 0.5*(g_L+g_R).A_f. The result:
// each incident face contributes  +0.25 * |A_f|^2 * (1/M_L + 1/M_R)  to the
// diagonal at i (sign^2 = 1, so strictly positive -> SPD-safe Jacobi). The
// per-face value is symmetric in L,R, so both endpoints receive the same
// contribution. Cross-face coupling (two distinct incident faces) is dropped;
// harmless for a preconditioner (only needs to be a good positive scaling).
//
// Mass MUST come from massNode (NODE-indexed, halo-filled) not the DOF-indexed
// d_mass: the neighbor endpoint can be a ghost with no DOF slot.
template<typename KeyType, typename RealType, typename ElementTag = HexTag>
__global__ void computeTetDDTDiagonalKernel(const KeyType* c0, const KeyType* c1,
                                            const KeyType* c2, const KeyType* c3,
                                            const KeyType* c4, const KeyType* c5,
                                            const KeyType* c6, const KeyType* c7,
                                            const RealType* areaVecX,
                                            const RealType* areaVecY,
                                            const RealType* areaVecZ,
                                            const RealType* massNode,
                                            RealType* diagAccNode,
                                            size_t startElem,
                                            size_t numLocal)
{
    size_t k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= numLocal) return;
    size_t e = startElem + k;
    constexpr int NPE = ElemTraits<ElementTag>::NodesPerElem;
    constexpr int NSCS = ElemTraits<ElementTag>::ScsPerElem;
    const KeyType* cc[8] = {c0, c1, c2, c3, c4, c5, c6, c7};
    KeyType n[NPE];
    for (int i = 0; i < NPE; ++i) n[i] = cc[i][e];

    #pragma unroll
    for (int ip = 0; ip < NSCS; ++ip)
    {
        int nodeL, nodeR; scsLR<ElementTag>(ip, nodeL, nodeR);
        KeyType iL = n[nodeL];
        KeyType iR = n[nodeR];

        size_t off = e * NSCS + ip;
        RealType ax = areaVecX[off], ay = areaVecY[off], az = areaVecZ[off];
        RealType A2 = ax*ax + ay*ay + az*az;

        RealType mL = massNode[iL], mR = massNode[iR];
        RealType invSum = RealType(0);
        if (mL > RealType(0)) invSum += RealType(1) / mL;
        if (mR > RealType(0)) invSum += RealType(1) / mR;
        RealType c = RealType(0.25) * A2 * invSum;

        atomicAdd(&diagAccNode[iL], c);
        atomicAdd(&diagAccNode[iR], c);
    }
}

// Fold owned-node diagonal accumulators into the per-DOF diagonal, flooring
// non-positive entries (mirrors extractDiagByDiagPtrKernel's robustness).
template<typename RealType>
__global__ void gatherTetDDTDiagToDofKernel(const RealType* diagAccNode,
                                            const int* nodeToDof,
                                            const uint8_t* ownership,
                                            RealType* diagDof,
                                            size_t numNodes,
                                            int numOwnedDofs)
{
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= numNodes) return;
    if (ownership[i] != 1) return;
    int dof = nodeToDof[i];
    if (dof < 0 || dof >= numOwnedDofs) return;
    atomicAdd(&diagDof[dof], diagAccNode[i]);
}

// Clipped Jacobi preconditioner: z[i] = r[i] / max(diag[dof(i)], epsClip)
// for owned nodes, 0 elsewhere. The clip floor is essential on wing-type
// meshes: high-aspect-ratio boundary-layer cells produce DDT diagonals
// down to ~4.6e-5 while interior diag ~12.3, a 5-orders-of-magnitude spread.
// Pure 1/diag would amplify residuals at the tiny-diag rows by ~250000x
// every iter, biasing the search direction and breaking pAp>0. The clip
// caps amplification at 1/epsClip while leaving the well-scaled bulk of
// the operator preconditioned correctly. epsClip=0 disables the clip
// (recovers the vanilla Jacobi).
template<typename RealType>
__global__ void jacobiPrecondNodeKernel(const RealType* r,
                                        const RealType* diag,
                                        const int* nodeToDof,
                                        const uint8_t* ownership,
                                        RealType epsClip,
                                        RealType* z,
                                        size_t numNodes)
{
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= numNodes) return;
    if (ownership[i] != 1) { z[i] = RealType(0); return; }
    int dof = nodeToDof[i];
    if (dof < 0) { z[i] = RealType(0); return; }
    RealType d = diag[dof];
    if (d < epsClip) d = epsClip;
    z[i] = r[i] / d;
}

// =============================================================================
// Advection scatter: per-node + reverse-halo. Computes net out-flux at each
// owned node for each velocity component q in {u, v, w}. Reused for all
// three predictor components by passing different q arrays.
//
// Three forms are available, selected at runtime via the `useSkewSymmetric` flag:
//
//   MARS_NS_ADV_UPWIND (default for cavity/channel; useSkewSymmetric=false):
//     q_face = q[iL] if mdot > 0 else q[iR]   (1st-order upwind)
//     flux   = mdot * q_face
//     Stable for any Re including high-Re, but injects/extracts KE proportional
//     to |mdot|. Fine when boundary dissipation (Dirichlet walls) absorbs it;
//     fatal for periodic NS because there is no wall to absorb the energy.
//
//   MARS_NS_ADV_SKEW (recommended for periodic; useSkewSymmetric=true):
//     Verstappen-Veldman discrete skew-symmetric form:
//       N_skew(u,q)_i = 1/2 (N_div + N_con)_i  =  N_div_i - 1/2 q_i (div u)_i
//     On an SCS-face flux scatter this collapses to the "3:1 stencil":
//       L gets  -0.25 * mdot * (3 q[L] + q[R])
//       R gets  +0.25 * mdot * (q[L] + 3 q[R])
//     Property: (N_skew q, q)_M = 0 exactly for ANY velocity field u (even
//     when div u != 0). Discrete kinetic energy is conserved by advection.
//     This is the canonical Nek5000 / Verstappen / Sandia-Nalu form.
//     Energy conservation is a SPATIAL property; works with any time
//     integrator (forward Euler still has O(dt) time-truncation drift).
//
//   MARS_NS_ADV_BJ (2nd-order Barth-Jespersen limited upwind; tet-only):
//     Like upwind, but the upwind node value is linearly reconstructed to the
//     face with a limited node gradient:
//       up      = (mdot>0) ? L : R
//       q_face  = q[up] + phi[up] * grad_q[up] . (M - x_up)
//     M is the SCS-edge midpoint, so (M - x_up) = +-0.5*(xR - xL). phi in [0,1]
//     is the Barth-Jespersen limiter that keeps q_face monotone (no new
//     extrema vs the edge-neighbor min/max). phi=0 collapses to 1st-order
//     upwind; phi=1 is the unlimited 2nd-order reconstruction. This matches
//     the mesh developers' legacy advection. Gradient and phi are computed in
//     runPredictorStep and halo-exchanged before this kernel runs.
//
// advMode selects the form at runtime: 0=skew, 1=upwind, 2=Barth-Jespersen.
// Sign convention matches the legacy upwind path: net flux out of L, into R.
// =============================================================================

template<typename KeyType, typename RealType, typename ElementTag = HexTag>
__global__ void explicitAdvectionFluxScatterPerNodeKernel(const KeyType* c0, const KeyType* c1,
                                                          const KeyType* c2, const KeyType* c3,
                                                          const KeyType* c4, const KeyType* c5,
                                                          const KeyType* c6, const KeyType* c7,
                                                          const RealType* vx,
                                                          const RealType* vy,
                                                          const RealType* vz,
                                                          const RealType* q,
                                                          const RealType* areaVecX,
                                                          const RealType* areaVecY,
                                                          const RealType* areaVecZ,
                                                          RealType* dqdtNode,
                                                          size_t startElem,
                                                          size_t numLocal,
                                                          int advMode,
                                                          // Barth-Jespersen inputs (advMode==2 only). For the convected
                                                          // component q: limiter phi[node] in [0,1] and node gradient
                                                          // grad_q. nodeX/Y/Z give the edge midpoint for reconstruction.
                                                          // All nullptr / unread for skew and plain upwind.
                                                          const RealType* phiQ,
                                                          const RealType* gradQx,
                                                          const RealType* gradQy,
                                                          const RealType* gradQz,
                                                          const RealType* nodeX,
                                                          const RealType* nodeY,
                                                          const RealType* nodeZ,
                                                          // FIX-B open faces (inlet/outlet pressure-Dirichlet, FREE
                                                          // velocity) have NO momentum boundary closure -- the SCS
                                                          // advection only sees interior faces, so a free open-face
                                                          // velocity feeds back through its own upwind flux (q->q^2)
                                                          // and detonates. openFace[node]=1 marks those nodes; the
                                                          // upwind value taken FROM an open-face node is clamped to
                                                          // the exterior reference 0 (OpenFOAM inletOutlet / Dong
                                                          // outflow). nullptr -> no clamp, byte-identical.
                                                          const uint8_t* openFace = nullptr)
{
    size_t k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= numLocal) return;
    size_t e = startElem + k;
    constexpr int NPE = ElemTraits<ElementTag>::NodesPerElem;
    constexpr int NSCS = ElemTraits<ElementTag>::ScsPerElem;
    const KeyType* cc[8] = {c0, c1, c2, c3, c4, c5, c6, c7};
    KeyType n[NPE];
    for (int i = 0; i < NPE; ++i) n[i] = cc[i][e];

    #pragma unroll
    for (int ip = 0; ip < NSCS; ++ip)
    {
        int nodeL, nodeR; scsLR<ElementTag>(ip, nodeL, nodeR);
        KeyType iL = n[nodeL];
        KeyType iR = n[nodeR];

        RealType vfx = RealType(0.5) * (vx[iL] + vx[iR]);
        RealType vfy = RealType(0.5) * (vy[iL] + vy[iR]);
        RealType vfz = RealType(0.5) * (vz[iL] + vz[iR]);

        size_t off = e * NSCS + ip;
        RealType mdot = vfx * areaVecX[off] + vfy * areaVecY[off] + vfz * areaVecZ[off];

        if (advMode == 0)
        {
            // Verstappen-Veldman discrete skew-symmetric advection.
            //
            // Decomposition:
            //   N_skew(u,q) = 1/2 [ div(u q)  +  (u . grad) q ]
            //              = div(u q) - 1/2 q (div u)
            //
            // Per face f between (L, R), with mdot outflow-positive at L:
            //   divergence flux: L <- -mdot*0.5*(q_L + q_R) ; R <- +mdot*0.5*(q_L + q_R)
            //   per-node -1/2 q (div u): at L it adds -1/2 q_L * mdot
            //                            at R it adds +1/2 q_R * mdot
            // Sum per face:
            //   L:  -0.5 * mdot * (2 q_L + q_R)
            //   R:  +0.5 * mdot * (q_L + 2 q_R)
            //
            // Discrete property: sum_i q_i (dq/dt)_i = 0 for ANY u, even when
            // div u != 0. Discrete KE is conserved by advection. Forward-Euler
            // still has O(dt) time-truncation drift, but no exponential
            // injection. Spatial property -- works with any time integrator.
            RealType qL = q[iL];
            RealType qR = q[iR];
            atomicAdd(&dqdtNode[iL], -RealType(0.5) * mdot * (RealType(2) * qL + qR));
            atomicAdd(&dqdtNode[iR], +RealType(0.5) * mdot * (qL + RealType(2) * qR));
        }
        else if (advMode == 1)
        {
            // 1st-order upwind (standard CVFEM, used by cavity/channel).
            KeyType up      = (mdot > RealType(0)) ? iL : iR;
            RealType q_face = q[up];
            // Open-face momentum closure: if the upwind value is drawn from a
            // free (un-anchored) open-face node, use the exterior reference 0
            // instead of its runaway value -- kills the q->q^2 feedback.
            if (openFace != nullptr && openFace[up]) q_face = RealType(0);
            RealType flux   = mdot * q_face;
            atomicAdd(&dqdtNode[iL], -flux);
            atomicAdd(&dqdtNode[iR], +flux);
        }
        else
        {
            // 2nd-order Barth-Jespersen limited upwind.
            // Reconstruct the upwind node value to the SCS-edge midpoint M and
            // limit the slope with the precomputed per-node phi. Midpoint
            // reconstruction (r = M - x_up = +-0.5*(xR-xL)) is a defensible
            // 2nd-order CVFEM target that needs only node coords; the full
            // dual-quad-centroid IP is a later refinement.
            KeyType up = (mdot > RealType(0)) ? iL : iR;
            RealType mx = RealType(0.5) * (nodeX[iL] + nodeX[iR]);
            RealType my = RealType(0.5) * (nodeY[iL] + nodeY[iR]);
            RealType mz = RealType(0.5) * (nodeZ[iL] + nodeZ[iR]);
            RealType rx = mx - nodeX[up];
            RealType ry = my - nodeY[up];
            RealType rz = mz - nodeZ[up];
            RealType recon = gradQx[up] * rx + gradQy[up] * ry + gradQz[up] * rz;
            RealType q_face = q[up] + phiQ[up] * recon;
            // Open-face momentum closure (see upwind branch): clamp the upwind
            // open-face node's contribution to the exterior reference 0.
            if (openFace != nullptr && openFace[up]) q_face = RealType(0);
            RealType flux   = mdot * q_face;
            atomicAdd(&dqdtNode[iL], -flux);
            atomicAdd(&dqdtNode[iR], +flux);
        }
    }
}

// =============================================================================
// Gradient scatter (B.4 pattern): three components in a single pass per call.
// For each SCS face f with midpoint pressure p_f = 0.5*(p[iL]+p[iR]) and area
// vector A_f pointing L->R: +p_f*A_f to L, -p_f*A_f to R. Three separate
// buffers because CUDA has no native 3-vector atomicAdd.
// =============================================================================

template<typename KeyType, typename RealType, typename ElementTag = HexTag>
__global__ void computeGradientPerNodeKernel(const KeyType* c0, const KeyType* c1,
                                             const KeyType* c2, const KeyType* c3,
                                             const KeyType* c4, const KeyType* c5,
                                             const KeyType* c6, const KeyType* c7,
                                             const RealType* p,
                                             const RealType* areaVecX,
                                             const RealType* areaVecY,
                                             const RealType* areaVecZ,
                                             RealType* gxAccNode,
                                             RealType* gyAccNode,
                                             RealType* gzAccNode,
                                             size_t startElem,
                                             size_t numLocal)
{
    size_t k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= numLocal) return;
    size_t e = startElem + k;
    constexpr int NPE = ElemTraits<ElementTag>::NodesPerElem;
    constexpr int NSCS = ElemTraits<ElementTag>::ScsPerElem;
    const KeyType* cc[8] = {c0, c1, c2, c3, c4, c5, c6, c7};
    KeyType n[NPE];
    for (int i = 0; i < NPE; ++i) n[i] = cc[i][e];

    #pragma unroll
    for (int ip = 0; ip < NSCS; ++ip)
    {
        int nodeL, nodeR; scsLR<ElementTag>(ip, nodeL, nodeR);
        KeyType iL = n[nodeL];
        KeyType iR = n[nodeR];
        RealType pf = RealType(0.5) * (p[iL] + p[iR]);

        size_t off = e * NSCS + ip;
        RealType cx = pf * areaVecX[off];
        RealType cy = pf * areaVecY[off];
        RealType cz = pf * areaVecZ[off];

        atomicAdd(&gxAccNode[iL], +cx);
        atomicAdd(&gyAccNode[iL], +cy);
        atomicAdd(&gzAccNode[iL], +cz);
        atomicAdd(&gxAccNode[iR], -cx);
        atomicAdd(&gyAccNode[iR], -cy);
        atomicAdd(&gzAccNode[iR], -cz);
    }
}

// Face mass-flux divergence per node, over the SAME SCS faces and with the SAME
// sign convention as explicitAdvectionFluxScatterPerNodeKernel (+mdot at L,
// -mdot at R). Only used by the conservative->advective correction below.
template<typename KeyType, typename RealType, typename ElementTag>
__global__ void accumulateFaceFluxDivergenceKernel(const KeyType* c0, const KeyType* c1,
                                                   const KeyType* c2, const KeyType* c3,
                                                   const KeyType* c4, const KeyType* c5,
                                                   const KeyType* c6, const KeyType* c7,
                                                   const RealType* vx,
                                                   const RealType* vy,
                                                   const RealType* vz,
                                                   const RealType* areaVecX,
                                                   const RealType* areaVecY,
                                                   const RealType* areaVecZ,
                                                   RealType* divUNode,
                                                   size_t startElem,
                                                   size_t numLocal)
{
    size_t k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= numLocal) return;
    size_t e = startElem + k;
    constexpr int NPE  = ElemTraits<ElementTag>::NodesPerElem;
    constexpr int NSCS = ElemTraits<ElementTag>::ScsPerElem;
    const KeyType* cc[8] = {c0, c1, c2, c3, c4, c5, c6, c7};
    KeyType n[NPE];
    for (int i = 0; i < NPE; ++i) n[i] = cc[i][e];

    #pragma unroll
    for (int ip = 0; ip < NSCS; ++ip)
    {
        int nodeL, nodeR; scsLR<ElementTag>(ip, nodeL, nodeR);
        KeyType iL = n[nodeL];
        KeyType iR = n[nodeR];
        RealType vfx = RealType(0.5) * (vx[iL] + vx[iR]);
        RealType vfy = RealType(0.5) * (vy[iL] + vy[iR]);
        RealType vfz = RealType(0.5) * (vz[iL] + vz[iR]);
        size_t off = e * NSCS + ip;
        RealType mdot = vfx * areaVecX[off] + vfy * areaVecY[off] + vfz * areaVecZ[off];
        atomicAdd(&divUNode[iL], +mdot);
        atomicAdd(&divUNode[iR], -mdot);
    }
}

// Conservative -> advective (non-conservative) correction, the OpenAccel
// navierStokesAssemblerNodeTerms.cpp:120-126 term. --upwind and --bj scatter
// mdot*q_face, which is the DIVERGENCE form div(u q); when the mass flux is not
// yet solenoidal that form manufactures momentum, and in a pump that shows up
// directly as an inflated peak velocity. Subtracting q*(div u) converts it to
// the advective form u.grad q, which does not.
//
// Sign is pinned by a property, not by algebra: for a CONSTANT q the advective
// form must give exactly zero for ANY u. The scatter gives advN[i] = -q*sum(mdot)
// there, and divU accumulates +sum(mdot) with the matching convention, so
// advN += q*divU cancels it exactly. (--skew already carries a HALF of this term
// by construction and must not be corrected again; the caller gates on advMode.)
template<typename RealType>
__global__ void addDivCorrectionKernel(RealType* advN,
                                       const RealType* q,
                                       const RealType* divU,
                                       const uint8_t* ownership,
                                       size_t numNodes)
{
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= numNodes) return;
    if (ownership[i] != 1) return;
    advN[i] += q[i] * divU[i];
}

// =============================================================================
// Barth-Jespersen limiter support kernels (used only when advScheme==
// BarthJespersen). Defined here, ABOVE runPredictorStep, so the predictor can
// launch them without a forward reference.
//
// CUDA has no native atomicMin/Max on double, so we do the standard atomicCAS
// loop on the 64-bit pattern. Monotone bit order of IEEE-754 doubles is NOT
// preserved across sign, so we compare the decoded double each iteration rather
// than comparing the raw bits. This is a limiter (not exactness-critical), but
// the CAS loop is exact anyway.
// =============================================================================
template<typename RealType>
__device__ __forceinline__ void atomicMinDouble(RealType* addr, RealType val)
{
    unsigned long long* a = reinterpret_cast<unsigned long long*>(addr);
    unsigned long long  old = *a, assumed;
    do {
        double cur = __longlong_as_double(static_cast<long long>(old));
        if (cur <= double(val)) break;               // already <= val, done
        assumed = old;
        old = atomicCAS(a, assumed,
                        static_cast<unsigned long long>(__double_as_longlong(double(val))));
    } while (assumed != old);
}

template<typename RealType>
__device__ __forceinline__ void atomicMaxDouble(RealType* addr, RealType val)
{
    unsigned long long* a = reinterpret_cast<unsigned long long*>(addr);
    unsigned long long  old = *a, assumed;
    do {
        double cur = __longlong_as_double(static_cast<long long>(old));
        if (cur >= double(val)) break;               // already >= val, done
        assumed = old;
        old = atomicCAS(a, assumed,
                        static_cast<unsigned long long>(__double_as_longlong(double(val))));
    } while (assumed != old);
}

// Seed qmin = qmax = q at every node before the neighbor min/max scatter, so a
// node with no scattered neighbor (shouldn't happen on a valid mesh, but is
// safe) still bounds itself.
template<typename RealType>
__global__ void bjSeedMinMaxKernel(const RealType* q, RealType* qmin, RealType* qmax, size_t numNodes)
{
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= numNodes) return;
    qmin[i] = q[i];
    qmax[i] = q[i];
}

// Neighbor min/max over edge-connected nodes. For each SCS edge (iL,iR) push
// the neighbor's value into this node's running min/max. After this scatter
// qmin[i]/qmax[i] hold min/max of q over {i} U {edge neighbors of i} that are
// reachable from this rank's OWNED elements.
//
// Halo: run over OWNED elements only; an owned boundary node's off-rank
// neighbors are completed by reverseExchangeNodeHaloMin/Max in the caller (a
// MIN/MAX fold -- the SUM-based reverse fold would corrupt min/max), then a
// forward exchangeNodeHalo publishes the complete owner bounds to ghosts.
template<typename KeyType, typename RealType, typename ElementTag = HexTag>
__global__ void bjNeighborMinMaxScatterKernel(const KeyType* c0, const KeyType* c1,
                                              const KeyType* c2, const KeyType* c3,
                                              const KeyType* c4, const KeyType* c5,
                                              const KeyType* c6, const KeyType* c7,
                                              const RealType* q,
                                              RealType* qmin, RealType* qmax,
                                              size_t startElem, size_t numElems)
{
    size_t k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= numElems) return;
    size_t e = startElem + k;
    constexpr int NPE = ElemTraits<ElementTag>::NodesPerElem;
    constexpr int NSCS = ElemTraits<ElementTag>::ScsPerElem;
    const KeyType* cc[8] = {c0, c1, c2, c3, c4, c5, c6, c7};
    KeyType n[NPE];
    for (int i = 0; i < NPE; ++i) n[i] = cc[i][e];

    #pragma unroll
    for (int ip = 0; ip < NSCS; ++ip)
    {
        int nodeL, nodeR; scsLR<ElementTag>(ip, nodeL, nodeR);
        KeyType iL = n[nodeL];
        KeyType iR = n[nodeR];
        RealType qL = q[iL];
        RealType qR = q[iR];
        atomicMinDouble<RealType>(&qmin[iL], qR);
        atomicMaxDouble<RealType>(&qmax[iL], qR);
        atomicMinDouble<RealType>(&qmin[iR], qL);
        atomicMaxDouble<RealType>(&qmax[iR], qL);
    }
}

// Barth-Jespersen limiter phi per node. For each face incident to a node, the
// reconstruction predicts a face delta Delta = grad_q[i] . (M - x_i). phi_face
// caps the slope so q[i]+phi*Delta does not exceed the neighbor bounds:
//   Delta > eps : phi = min(1, (qmax-q)/Delta)
//   Delta < -eps: phi = min(1, (qmin-q)/Delta)
//   else        : phi = 1
// phi[i] is the MIN of phi_face over all faces incident to i. Seed phi=1
// (bjSeedPhi) then atomicMin each face's phi into both endpoints.
template<typename RealType>
__global__ void bjSeedPhiKernel(RealType* phi, size_t numNodes)
{
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= numNodes) return;
    phi[i] = RealType(1);
}

template<typename KeyType, typename RealType, typename ElementTag = HexTag>
__global__ void bjLimiterScatterKernel(const KeyType* c0, const KeyType* c1,
                                       const KeyType* c2, const KeyType* c3,
                                       const KeyType* c4, const KeyType* c5,
                                       const KeyType* c6, const KeyType* c7,
                                       const RealType* q,
                                       const RealType* qmin, const RealType* qmax,
                                       const RealType* gradQx,
                                       const RealType* gradQy,
                                       const RealType* gradQz,
                                       const RealType* nodeX,
                                       const RealType* nodeY,
                                       const RealType* nodeZ,
                                       RealType* phi,
                                       size_t startElem, size_t numElems)
{
    size_t k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= numElems) return;
    size_t e = startElem + k;
    constexpr int NPE = ElemTraits<ElementTag>::NodesPerElem;
    constexpr int NSCS = ElemTraits<ElementTag>::ScsPerElem;
    const KeyType* cc[8] = {c0, c1, c2, c3, c4, c5, c6, c7};
    KeyType n[NPE];
    for (int i = 0; i < NPE; ++i) n[i] = cc[i][e];

    const RealType eps = RealType(1e-12);

    #pragma unroll
    for (int ip = 0; ip < NSCS; ++ip)
    {
        int nodeL, nodeR; scsLR<ElementTag>(ip, nodeL, nodeR);
        KeyType iL = n[nodeL];
        KeyType iR = n[nodeR];

        RealType mx = RealType(0.5) * (nodeX[iL] + nodeX[iR]);
        RealType my = RealType(0.5) * (nodeY[iL] + nodeY[iR]);
        RealType mz = RealType(0.5) * (nodeZ[iL] + nodeZ[iR]);

        // phi_face seen from each endpoint of this edge.
        #pragma unroll
        for (int side = 0; side < 2; ++side)
        {
            KeyType i = (side == 0) ? iL : iR;
            RealType rx = mx - nodeX[i];
            RealType ry = my - nodeY[i];
            RealType rz = mz - nodeZ[i];
            RealType delta = gradQx[i] * rx + gradQy[i] * ry + gradQz[i] * rz;
            RealType phi_face;
            if (delta > eps)
                phi_face = fmin(RealType(1), (qmax[i] - q[i]) / delta);
            else if (delta < -eps)
                phi_face = fmin(RealType(1), (qmin[i] - q[i]) / delta);
            else
                phi_face = RealType(1);
            // Clamp to [0,1]: (qmax-q) is >=0 and (qmin-q) is <=0 by
            // construction, so the ratio is >=0; the fmin caps at 1. Guard the
            // floor anyway against roundoff that could make qmax<q by an ulp.
            phi_face = fmax(RealType(0), phi_face);
            atomicMinDouble<RealType>(&phi[i], phi_face);
        }
    }
}

// Path A: literal transpose of the divergence scatter, so that the Chorin
// projection identity D u^{n+1} = D u** - (dt/rho) D D^T phi cancels exactly.
//
// The divergence kernel writes:
//   divAcc[L] += +0.5 * A_f . (u[L] + u[R])
//   divAcc[R] += -0.5 * A_f . (u[L] + u[R])
// Block-transposing the per-face 2x2 contribution gives:
//   gradAcc[L] += +0.5 * A_f * (p[L] - p[R])
//   gradAcc[R] += +0.5 * A_f * (p[L] - p[R])   (same sign as L, NOT opposite)
// That same-sign scatter of dp=0.5*(p[L]-p[R]) is what distinguishes this from
// computeGradientPerNodeKernel, which uses (p[L]+p[R]) with opposite signs and
// is the gradient one would get from independent integration by parts.
template<typename KeyType, typename RealType, typename ElementTag = HexTag>
__global__ void applyDivTransposePerNodeKernel(const KeyType* c0, const KeyType* c1,
                                                const KeyType* c2, const KeyType* c3,
                                                const KeyType* c4, const KeyType* c5,
                                                const KeyType* c6, const KeyType* c7,
                                                const RealType* p,
                                                const RealType* areaVecX,
                                                const RealType* areaVecY,
                                                const RealType* areaVecZ,
                                                RealType* gxAccNode,
                                                RealType* gyAccNode,
                                                RealType* gzAccNode,
                                                size_t startElem,
                                                size_t numLocal)
{
    size_t k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= numLocal) return;
    size_t e = startElem + k;
    constexpr int NPE = ElemTraits<ElementTag>::NodesPerElem;
    constexpr int NSCS = ElemTraits<ElementTag>::ScsPerElem;
    const KeyType* cc[8] = {c0, c1, c2, c3, c4, c5, c6, c7};
    KeyType n[NPE];
    for (int i = 0; i < NPE; ++i) n[i] = cc[i][e];

    #pragma unroll
    for (int ip = 0; ip < NSCS; ++ip)
    {
        int nodeL, nodeR; scsLR<ElementTag>(ip, nodeL, nodeR);
        KeyType iL = n[nodeL];
        KeyType iR = n[nodeR];
        RealType dp = RealType(0.5) * (p[iL] - p[iR]);

        size_t off = e * NSCS + ip;
        RealType cx = dp * areaVecX[off];
        RealType cy = dp * areaVecY[off];
        RealType cz = dp * areaVecZ[off];

        atomicAdd(&gxAccNode[iL], cx);
        atomicAdd(&gyAccNode[iL], cy);
        atomicAdd(&gzAccNode[iL], cz);
        atomicAdd(&gxAccNode[iR], cx);
        atomicAdd(&gyAccNode[iR], cy);
        atomicAdd(&gzAccNode[iR], cz);
    }
}

// NOTE: this kernel is currently UNUSED. Per-element assembly of A = D M^-1 D^T
// is fundamentally insufficient because the per-node M^-1 step in
// applyDDTPerNode couples ANY pair of SCS faces (f, g) that share an
// intermediate node i -- regardless of which element they belong to. A
// per-element kernel only sees its OWN 12 faces, so the cross-element
// face-pair contributions to A[r, c] (where r is in element e, c in element
// e', and the pair shares an intermediate node) are silently dropped.
// Validated on 1 rank: assembled-CG converges to a different solution than
// matrix-free CG (which is bit-for-bit correct against the reference).
//
// Correct assembly would require a node-driven kernel that gathers the
// node-to-element-to-face adjacency, then enumerates (g, f) pairs per
// node across all touching elements. Left for later (see TGV_HANDOFF.md);
// production path is matrix-free CG.
//
// The pair-double-sum derivation is kept below for reference. With
// sigma_h(n) = +1 if n==L_h, -1 if n==R_h:
//   A[r,c] = 0.25 * sum_{face pair (g,f)} sigma_g(r) sigma_f(c) (A_g . A_f) *
//            sum_{i in {L_g,R_g} INTERSECT {L_f,R_f}} (1/V[i])
//
// Per-element implementation: enumerate the 8 nodes; for each node i with
// the 3 SCS faces incident on it, enumerate ordered pairs (g, f) of incident
// faces. The pair contributes to A[r, c] for the 2x2 grid (r in {L_g, R_g},
// c in {L_f, R_f}) scaled by 1/V[i]. ONLY captures within-element pairs --
// cross-element pairs sharing an intermediate i across element boundaries
// are NOT captured.
template<typename KeyType, typename RealType>
__global__ void assembleDDTPerElementKernel(const KeyType* c0, const KeyType* c1,
                                            const KeyType* c2, const KeyType* c3,
                                            const KeyType* c4, const KeyType* c5,
                                            const KeyType* c6, const KeyType* c7,
                                            const RealType* areaVecX,
                                            const RealType* areaVecY,
                                            const RealType* areaVecZ,
                                            const int* nodeToDof,
                                            const uint8_t* ownership,
                                            const RealType* lumpedMassNode, // per NODE (incl ghosts)
                                            const int* rowPtr,
                                            const int* colInd,
                                            int numOwnedDofs,
                                            RealType* values,
                                            size_t startElem,
                                            size_t numLocal)
{
    size_t k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= numLocal) return;
    size_t e = startElem + k;
    KeyType n[8] = {c0[e], c1[e], c2[e], c3[e], c4[e], c5[e], c6[e], c7[e]};

    // Per-node incidence: each hex corner touches 3 SCS faces (see d_hexLRSCV).
    // Indices into the 12-face local table. Listed in (face_idx, sign) pairs
    // where sign is sigma_face(node) = +1 if node is L, -1 if node is R.
    // Reading off d_hexLRSCV:
    //   0:(0,1), 1:(1,2), 2:(2,3), 3:(0,3),
    //   4:(4,5), 5:(5,6), 6:(6,7), 7:(4,7),
    //   8:(0,4), 9:(1,5), 10:(2,6), 11:(3,7)
    constexpr int nodeFaces[8][3] = { {0,3,8},  {0,1,9},  {1,2,10}, {2,3,11},
                                       {4,7,8},  {4,5,9},  {5,6,10}, {6,7,11} };

    // Cache the 12 area vectors locally so the inner double-loop reuses them.
    RealType Ax[12], Ay[12], Az[12];
    #pragma unroll
    for (int ip = 0; ip < 12; ++ip)
    {
        size_t off = e * 12 + ip;
        Ax[ip] = areaVecX[off];
        Ay[ip] = areaVecY[off];
        Az[ip] = areaVecZ[off];
    }

    // Iterate intermediate node i in {0..7}; the 1/V[i] factor multiplies the
    // pair contribution. V is read from per-NODE lumped mass (halo-correct).
    #pragma unroll
    for (int iLocal = 0; iLocal < 8; ++iLocal)
    {
        KeyType iGlob = n[iLocal];
        RealType vi = lumpedMassNode[iGlob];
        if (!(vi > RealType(0))) continue;
        RealType invVi = RealType(1) / vi;

        // For each ordered pair (g, f) of faces both incident to node i:
        //   - g contributes to rows r in {L_g, R_g}
        //   - f contributes to cols c in {L_f, R_f}
        // 3*3 = 9 face pairs per intermediate node, 8 nodes -> 72 pairs total
        // per element. Each pair writes a 2x2 block (4 atomic adds), giving
        // 288 atomic adds per element, vs the previous 96 (12 faces * 8).
        #pragma unroll
        for (int gi = 0; gi < 3; ++gi)
        {
            int gFace = nodeFaces[iLocal][gi];
            int gL = d_hexLRSCV[gFace * 2];
            int gR = d_hexLRSCV[gFace * 2 + 1];
            RealType agx = Ax[gFace], agy = Ay[gFace], agz = Az[gFace];

            #pragma unroll
            for (int fi = 0; fi < 3; ++fi)
            {
                int fFace = nodeFaces[iLocal][fi];
                int fL = d_hexLRSCV[fFace * 2];
                int fR = d_hexLRSCV[fFace * 2 + 1];
                RealType afx = Ax[fFace], afy = Ay[fFace], afz = Az[fFace];

                RealType dot   = agx*afx + agy*afy + agz*afz;
                RealType scale = RealType(0.25) * dot * invVi;

                // 2x2 block: rows = {L_g, R_g}, cols = {L_f, R_f}.
                // sigma_g(L_g) = +1, sigma_g(R_g) = -1.
                int   rIdx[2] = {gL, gR};
                int   cIdx[2] = {fL, fR};
                RealType sigR[2] = {RealType(+1), RealType(-1)};
                RealType sigC[2] = {RealType(+1), RealType(-1)};

                #pragma unroll
                for (int rr = 0; rr < 2; ++rr)
                {
                    KeyType nodeR = n[rIdx[rr]];
                    if (ownership[nodeR] != 1) continue;
                    int dofR = nodeToDof[nodeR];
                    if (dofR < 0 || dofR >= numOwnedDofs) continue;
                    int rs = rowPtr[dofR];
                    int re = rowPtr[dofR + 1];

                    #pragma unroll
                    for (int cc = 0; cc < 2; ++cc)
                    {
                        KeyType nodeC = n[cIdx[cc]];
                        int dofC = nodeToDof[nodeC];
                        if (dofC < 0) continue;
                        RealType v = sigR[rr] * sigC[cc] * scale;
                        fem::atomicAddSparseEntry(values, colInd, rs, re, dofC, v);
                    }
                }
            }
        }
    }
}

// Node-driven assembly of A = D M^-1 D^T into a CSR matrix sharing K's
// 27-NNZ full-element sparsity. Replicates matrix-free applyDDTPerNode
// EXACTLY, including cross-element face-pair contributions through the
// per-node M^-1 step.
//
// One CUDA thread per OWNED node i. For each i, we gather ALL SCS faces
// incident to i across every element that touches i (via the node->element
// CSR adjacency map d_nodeToElementOffsets/d_nodeToElementList). For each
// touching element e, we find which local corner of e is node i (search
// the 8 connectivity entries), then look up the 3 incident SCS faces of
// e at that corner and append each as a face record (other_node, area,
// sigma) to a per-thread list.
//
// Then we double-loop over the ordered (g, f) pairs of incident faces and
// contribute
//   delta_A[i, c] = 0.25 * sigma_g(i) * sigma_f(c) * (A_g . A_f) / V[i]
// for c in {i, other_f}. Row "other_g" is NOT written here -- it is owned
// by another node thread, which will fill that row from its own
// perspective. Each owned row is therefore written by exactly one thread.
//
// This is exactly the analytical expansion of the matrix-free chain
// D^T (scatter), M^-1 (per-node divide), D (scatter) applied to a unit
// vector e_c -- so the assembled matrix is bit-identical to the operator.
//
// Hex8 specific: 3 SCS faces per incident element. A structured hex mesh has
// at most 8 elements per node (24 faces); unstructured hex meshes have more
// (12 in a gmsh-recombined quad mesh extruded to hexes: 36 faces). The faces
// are stored in a fixed-size array of ElemTraits<HexTag>::MaxFacesPerNode;
// a node with more counts in *overflow (setup aborts on it).
template<typename KeyType, typename RealType>
__global__ void assembleDDTPerNodeKernel(const KeyType* c0, const KeyType* c1,
                                         const KeyType* c2, const KeyType* c3,
                                         const KeyType* c4, const KeyType* c5,
                                         const KeyType* c6, const KeyType* c7,
                                         const RealType* areaVecX,
                                         const RealType* areaVecY,
                                         const RealType* areaVecZ,
                                         const KeyType* nodeToElemOffsets,
                                         const KeyType* nodeToElemList,
                                         const int* nodeToDof,
                                         const uint8_t* ownership,
                                         const RealType* lumpedMassNode,
                                         const int* rowPtr,
                                         const int* colInd,
                                         int numOwnedDofs,
                                         RealType* values,
                                         size_t numNodes,
                                         int* overflow)
{
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= numNodes) return;
    if (ownership[i] != 1) return;
    int dofI = nodeToDof[i];
    if (dofI < 0 || dofI >= numOwnedDofs) return;

    RealType vi = lumpedMassNode[i];
    if (!(vi > RealType(0))) return;
    RealType invVi = RealType(1) / vi;

    // Per-node incidence: which 3 of the 12 local SCS faces touch each
    // local corner.
    constexpr int nodeFaces[8][3] = { {0,3,8},  {0,1,9},  {1,2,10}, {2,3,11},
                                       {4,7,8},  {4,5,9},  {5,6,10}, {6,7,11} };

    constexpr int MAX_FACES = ElemTraits<HexTag>::MaxFacesPerNode;
    if (KeyType(3) * (nodeToElemOffsets[i + 1] - nodeToElemOffsets[i]) > KeyType(MAX_FACES))
    {
        atomicAdd(overflow, 1);
        return;
    }
    int      incCount = 0;
    KeyType  incOtherNode[MAX_FACES];
    int      incOtherDof[MAX_FACES];
    RealType incAx[MAX_FACES], incAy[MAX_FACES], incAz[MAX_FACES];
    int8_t   incSigma[MAX_FACES];

    KeyType eStart = nodeToElemOffsets[i];
    KeyType eEnd   = nodeToElemOffsets[i + 1];
    for (KeyType ep = eStart; ep < eEnd; ++ep)
    {
        KeyType e = nodeToElemList[ep];
        KeyType en[8] = {c0[e], c1[e], c2[e], c3[e], c4[e], c5[e], c6[e], c7[e]};
        int iLocal = -1;
        #pragma unroll
        for (int k = 0; k < 8; ++k) if (en[k] == (KeyType)i) iLocal = k;
        if (iLocal < 0) continue;

        #pragma unroll
        for (int gi = 0; gi < 3; ++gi)
        {
            if (incCount >= MAX_FACES) break;
            int gFace = nodeFaces[iLocal][gi];
            int gL_local = d_hexLRSCV[gFace * 2];
            int gR_local = d_hexLRSCV[gFace * 2 + 1];
            int sigma = (iLocal == gL_local) ? +1 : -1;
            int otherLocal = (iLocal == gL_local) ? gR_local : gL_local;
            KeyType otherNode = en[otherLocal];
            size_t off = e * 12 + gFace;

            incOtherNode[incCount] = otherNode;
            incOtherDof[incCount]  = nodeToDof[otherNode];
            incAx[incCount]        = areaVecX[off];
            incAy[incCount]        = areaVecY[off];
            incAz[incCount]        = areaVecZ[off];
            incSigma[incCount]     = int8_t(sigma);
            incCount++;
        }
    }

    // Row r=i is owned by THIS thread; write that row directly.
    int rs_i = rowPtr[dofI];
    int re_i = rowPtr[dofI + 1];

    // Double-loop over face pairs (g, f) at intermediate node i.
    // The 2x2 contribution to A is at rows r in {i, other_g}, cols c in
    // {i, other_f} with signs sigma_g(r) * sigma_f(c).
    //   sigma_g(i)        = sg_i        sigma_g(other_g) = -sg_i
    //   sigma_f(i)        = sf_i        sigma_f(other_f) = -sf_i
    // We must write all four cells because no other node's thread will
    // ever visit this pair at intermediate i (other_g's thread iterates
    // pairs at intermediate other_g, not at i). Writes to "other" rows
    // gate on ownership[other_g] == 1.
    for (int g = 0; g < incCount; ++g)
    {
        RealType agx = incAx[g], agy = incAy[g], agz = incAz[g];
        int sg_i = incSigma[g];
        KeyType otherG_node = incOtherNode[g];
        // Look up row info for other_g if owned.
        int otherG_dof = -1;
        int rs_og = 0, re_og = 0;
        if (ownership[otherG_node] == 1)
        {
            otherG_dof = nodeToDof[otherG_node];
            if (otherG_dof >= 0 && otherG_dof < numOwnedDofs)
            {
                rs_og = rowPtr[otherG_dof];
                re_og = rowPtr[otherG_dof + 1];
            }
            else otherG_dof = -1;
        }

        for (int f = 0; f < incCount; ++f)
        {
            RealType dot   = agx * incAx[f] + agy * incAy[f] + agz * incAz[f];
            RealType scale = RealType(0.25) * dot * invVi;
            int sf_i = incSigma[f];
            int otherF_dof = incOtherDof[f];
            RealType base = RealType(sg_i) * RealType(sf_i) * scale;
            // (r=i,         c=i):         + base
            // (r=i,         c=other_f):   - base   (sigma_f(other_f)=-sf_i)
            // (r=other_g,   c=i):         - base   (sigma_g(other_g)=-sg_i)
            // (r=other_g,   c=other_f):   + base
            fem::atomicAddSparseEntry(values, colInd, rs_i, re_i, dofI,  base);
            if (otherF_dof >= 0)
                fem::atomicAddSparseEntry(values, colInd, rs_i, re_i, otherF_dof, -base);
            if (otherG_dof >= 0)
            {
                fem::atomicAddSparseEntry(values, colInd, rs_og, re_og, dofI, -base);
                if (otherF_dof >= 0)
                    fem::atomicAddSparseEntry(values, colInd, rs_og, re_og, otherF_dof, base);
            }
        }
    }
}

// Tet4 node-driven assembly of A = D M^-1 D^T. Identical math and scatter
// pattern as assembleDDTPerNodeKernel (hex) -- the analytic stencil
//   delta_A[i,c] = 0.25 * sigma_g(i) * sigma_f(c) * (A_g . A_f) / V[i]
// is element-agnostic. Only the geometry differs: tet has 4 corners, 6 SCS
// edges (d_tetLRSCV), and the per-corner incidence
//   nodeFaces[4][3] = {{0,2,3},{0,1,4},{1,2,5},{3,4,5}}
// derived from d_tetLRSCV faces 0(0,1) 1(1,2) 2(0,2) 3(0,3) 4(1,3) 5(2,3):
//   node0 in faces {0L,2L,3L}, node1 in {0R,1L,4L}, node2 in {1R,2R,5L},
//   node3 in {3R,4R,5R}.
// This MUST stay in lock-step with buildDDTEdgeListKernelTet so every column
// the assembler writes exists in the sparsity pattern. Area vectors are
// per-element-per-SCS at offset e*6+gFace. The per-node M^-1 (V[i]) in the
// middle is why this is node-driven, not per-element: cross-element face pairs
// that share node i must both contribute to A[*, *] through 1/V[i].
// Assemble the PSPG stabilization tau*L into the SAME DDT CSR. L is the linear-
// tet stiffness L[i][j] = Vol*(dNdx_i . dNdx_j); we add tau*L[i][j] to A[dof_i,dof_j].
// Element-driven (one thread per element, 4x4 local stencil) -- mirrors the BD
// assemble. Its support is a SUBSET of the DDT two-hop sparsity, so every (i,j)
// entry already exists in the pattern (atomicAddSparseEntry no-ops if missing,
// which would only happen for a node beyond the sparsity neighbour cap). This is
// the SAME tau*L the matrix-free applyPSPGLaplacianTetKernel adds, so the
// assembled operator A+tau*L matches the matrix-free A+tau*L. tau is a LENGTH^2
// (~h^2/24). Beyond consistency, tau*L is a true SPD Laplacian that regularizes
// the bare Gram-form DDT toward diagonal dominance -> makes Jacobi/AMG tractable.
template<typename KeyType, typename RealType>
__global__ void assemblePSPGStiffnessTetKernel(
    const KeyType* c0, const KeyType* c1, const KeyType* c2, const KeyType* c3,
    const RealType* nodeX, const RealType* nodeY, const RealType* nodeZ,
    const int* nodeToDof, const uint8_t* ownership,
    const int* rowPtr, const int* colInd, int numOwnedDofs,
    RealType tau, RealType* values, size_t numElem)
{
    size_t e = blockIdx.x * blockDim.x + threadIdx.x;
    if (e >= numElem) return;
    constexpr int NPE = ElemTraits<TetTag>::NodesPerElem;   // 4
    const KeyType* cc[4] = {c0, c1, c2, c3};
    KeyType n[NPE];
    for (int i = 0; i < NPE; ++i) n[i] = cc[i][e];
    RealType coords[4][3];
    for (int i = 0; i < NPE; ++i) {
        coords[i][0] = nodeX[n[i]];
        coords[i][1] = nodeY[n[i]];
        coords[i][2] = nodeZ[n[i]];
    }
    RealType det, dNdx[4][3];
    Tet4CVFEM::jacobian_and_dNdx<RealType>(coords, det, dNdx);
    // element volume = det/6 (Tet4CVFEM convention); guard degenerate tets.
    RealType vol = det / RealType(6);
    if (!(vol > RealType(0))) return;
    RealType coef = tau * vol;
    // scatter the 4x4 stiffness; only OWNED rows (dof_i valid) get written.
    for (int i = 0; i < NPE; ++i) {
        int dofI = nodeToDof[n[i]];
        if (ownership[n[i]] != 1) continue;
        if (dofI < 0 || dofI >= numOwnedDofs) continue;
        int rs = rowPtr[dofI], re = rowPtr[dofI + 1];
        for (int j = 0; j < NPE; ++j) {
            int dofJ = nodeToDof[n[j]];
            if (dofJ < 0) continue;
            RealType kij = coef * (dNdx[i][0]*dNdx[j][0]
                                 + dNdx[i][1]*dNdx[j][1]
                                 + dNdx[i][2]*dNdx[j][2]);
            fem::atomicAddSparseEntry(values, colInd, rs, re, dofJ, kij);
        }
    }
}

// Galerkin stiffness assembled into the DDT sparsity pattern, scaled by (1-c).
//
// Companion to the Rhie-Chow blend below. K's stencil is strictly INSIDE the DDT one -- verified
// numerically in scripts/rc_sparsity_check.py: on a 2-tet mesh A_gram has 25 nonzeros to K's 19,
// six of them outside K's pattern (the 2-ring coupling through a shared face), and zero K entries
// outside A_gram's. So K can be written into the wider pattern, but not the reverse: truncating
// A_gram to K's pattern would drop those entries and destroy the zero row sums that put constants
// in the null space, which is what makes the operator solvable at all.
template<typename KeyType, typename RealType>
__global__ void assembleScaledStiffnessIntoDDTKernel(
    const KeyType* c0, const KeyType* c1, const KeyType* c2, const KeyType* c3,
    const RealType* nodeX, const RealType* nodeY, const RealType* nodeZ,
    RealType scale,
    const int* nodeToDof, const uint8_t* ownership,
    const int* rowPtr, const int* colInd, int numOwnedDofs,
    RealType* values, size_t numElem)
{
    size_t e = blockIdx.x * blockDim.x + threadIdx.x;
    if (e >= numElem) return;
    constexpr int NPE = ElemTraits<TetTag>::NodesPerElem;
    const KeyType* cc[4] = {c0, c1, c2, c3};
    KeyType n[NPE];
    for (int i = 0; i < NPE; ++i) n[i] = cc[i][e];
    RealType coords[4][3];
    for (int i = 0; i < NPE; ++i)
    {
        coords[i][0] = nodeX[n[i]];
        coords[i][1] = nodeY[n[i]];
        coords[i][2] = nodeZ[n[i]];
    }
    RealType det, dNdx[4][3];
    Tet4CVFEM::jacobian_and_dNdx<RealType>(coords, det, dNdx);
    const RealType vol = det / RealType(6);
    if (!(vol > RealType(0))) return;
    const RealType coef = scale * vol;
    for (int i = 0; i < NPE; ++i)
    {
        if (ownership[n[i]] != 1) continue;
        int dofI = nodeToDof[n[i]];
        if (dofI < 0 || dofI >= numOwnedDofs) continue;
        const int rs = rowPtr[dofI], re = rowPtr[dofI + 1];
        for (int j = 0; j < NPE; ++j)
        {
            int dofJ = nodeToDof[n[j]];
            if (dofJ < 0) continue;
            const RealType kij = coef * (dNdx[i][0]*dNdx[j][0]
                                       + dNdx[i][1]*dNdx[j][1]
                                       + dNdx[i][2]*dNdx[j][2]);
            fem::atomicAddSparseEntry(values, colInd, rs, re, dofJ, kij);
        }
    }
}

// OpenAccel's "rhie-chow sensitivities" -- the half of Rhie-Chow that belongs in the MATRIX.
// (their pressureCorrection/pressureCorrectionAssemblerElemTerms.cpp:548-566)
//
// The stabilized SCS mass flux is
//     mdot_ip = u_ip.A + tau*( G(p) - grad_e(p) ).A
// and `grad_e(p)` is LINEAR in the pressure. Writing p^{n+1} = p^n + phi, the `grad_e(phi)` part
// is linear in the UNKNOWN and therefore belongs on the left-hand side; only `G(p^n) - grad_e(p^n)`
// is genuinely explicit.
//
// MARS previously put the WHOLE term on the RHS. That is why it did not work: the projection then
// drives div(stabilized flux) = 0 using an operator (K + tau*L) that knows nothing about the
// stabilization in the flux, so the mismatch comes straight back out as raw divergence. Measured:
// div*L/U = 2338 against a 2.16 baseline, and UNCHANGED by three SIMPLE outer correctors, because
// correcting makes phi consistent with the operator and the operator was the wrong one.
//
// Assembling it here makes the operator consistent with the flux, which is what OpenAccel does and
// what we were missing. The same per-node D scales both -- that is the entire point.
//
// SIGN AND SCALING -- both got this wrong on the first attempt, so the derivation is written out.
//
// The solved system is `K phi = -(rho/dtEff) * divAcc` (see buildPressureRhsKernel and the invDt
// at the pressure solve, which is 3/(2dt) under BDF2). K is the BARE Galerkin Laplacian: the
// rho/dtEff lives in the RHS coefficient, NOT in K.
//
// The flux carries `-D*grad_e(phi).A`, scattered +flow to iL and -flow to iR. So
//     divAcc_iL += -D * sum_ic phi_ic (dNdx_ic . A)
// and moving that to the left through the RHS coefficient gives the matrix entries
//     [iL][ic] = -(rho/dtEff) * D * (dNdx_ic . A)
//     [iR][ic] = +(rho/dtEff) * D * (dNdx_ic . A)
//
// Two checks that it is the right sign: (a) against the compact form
// `-tau*(p_R-p_L)*|A|^2/(A.dx)`, whose matrix has a POSITIVE diagonal, like K and like PSPG's
// tau*L; (b) dNdx_L points toward node L while A points away from L's control volume, so
// (dNdx_L . A) < 0 and the leading minus makes the diagonal positive.
//
// The scaling matters enormously: rho/dtEff is ~5e8 for the pump. Omitting it made the whole
// contribution ~1e-9 of K, i.e. a no-op.
//
// Note the product is nearly dt-INDEPENDENT: a_P is mass-dominated (~M/dtEff), so
// D ~ alpha_u*dtEff/rho and (rho/dtEff)*D ~ alpha_u. That is why assembling once at setup is
// sound. It would NOT be sound with adaptive dt (--cfl), where a_P changes every step -- the
// operator would have to be rebuilt.
template<typename KeyType, typename RealType>
__global__ void assembleRhieChowSensitivityTetKernel(
    const KeyType* c0, const KeyType* c1, const KeyType* c2, const KeyType* c3,
    const RealType* nodeX, const RealType* nodeY, const RealType* nodeZ,
    const RealType* areaVecX, const RealType* areaVecY, const RealType* areaVecZ,
    const RealType* tauNode,      // per-node D = alpha_u*V/(a_P*rho); null -> tauScalar
    RealType tauScalar,
    RealType rhoOverDtEff,        // the RHS coefficient; the matrix must carry it too
    const int* nodeToDof, const uint8_t* ownership,
    const int* rowPtr, const int* colInd, int numOwnedDofs,
    RealType* values, size_t startElem, size_t numLocal)
{
    size_t k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= numLocal) return;
    size_t e = startElem + k;   // area vectors are sized elementCount, so they take e, not k

    constexpr int NPE  = ElemTraits<TetTag>::NodesPerElem;   // 4
    constexpr int NSCS = ElemTraits<TetTag>::ScsPerElem;     // 6
    const KeyType* cc[4] = {c0, c1, c2, c3};
    KeyType n[NPE];
    for (int i = 0; i < NPE; ++i) n[i] = cc[i][e];

    RealType coords[4][3];
    for (int i = 0; i < NPE; ++i)
    {
        coords[i][0] = nodeX[n[i]];
        coords[i][1] = nodeY[n[i]];
        coords[i][2] = nodeZ[n[i]];
    }
    RealType det, dNdx[4][3];
    Tet4CVFEM::jacobian_and_dNdx<RealType>(coords, det, dNdx);
    if (!(det > RealType(0))) return;   // degenerate tet

    // One scatter helper so the L/R rows cannot drift apart.
    auto scatterRow = [&] (KeyType nodeRow, int ic, RealType val)
    {
        if (ownership[nodeRow] != 1) return;
        int dofI = nodeToDof[nodeRow];
        if (dofI < 0 || dofI >= numOwnedDofs) return;
        int dofJ = nodeToDof[n[ic]];
        if (dofJ < 0) return;
        fem::atomicAddSparseEntry(values, colInd, rowPtr[dofI], rowPtr[dofI + 1], dofJ, val);
    };

    for (int ip = 0; ip < NSCS; ++ip)
    {
        int nodeL, nodeR;
        scsLR<TetTag>(ip, nodeL, nodeR);
        const KeyType iL = n[nodeL], iR = n[nodeR];

        const size_t off = e * NSCS + ip;
        const RealType Ax = areaVecX[off], Ay = areaVecY[off], Az = areaVecZ[off];

        // Same face coefficient the flux term uses: the average of the two endpoints.
        const RealType D = tauNode ? RealType(0.5) * (tauNode[iL] + tauNode[iR]) : tauScalar;
        if (!(D > RealType(0))) continue;

        for (int ic = 0; ic < NPE; ++ic)
        {
            const RealType lhs =
                -rhoOverDtEff * D * (dNdx[ic][0] * Ax + dNdx[ic][1] * Ay + dNdx[ic][2] * Az);
            scatterRow(iL, ic, +lhs);
            scatterRow(iR, ic, -lhs);
        }
    }
}

template<typename KeyType, typename RealType>
__global__ void assemble_outlet_pressure_sensitivity_kernel(
    const KeyType* c0, const KeyType* c1, const KeyType* c2, const KeyType* c3,
    const int* tri_node, const int* tri_element, const int* tri_opposite,
    const RealType* area_x, const RealType* area_y, const RealType* area_z,
    const RealType* node_x, const RealType* node_y, const RealType* node_z,
    const RealType* coefficient_node, RealType coefficient_scalar, RealType rho_over_dt,
    const int* node_to_dof, const uint8_t* ownership,
    const int* row_ptr, const int* col_ind, int num_owned_dofs,
    int num_total_dofs, RealType* values, int* invalid_anchor, int num_facets)
{
    const int f = blockIdx.x * blockDim.x + threadIdx.x;
    if (f >= num_facets) return;
    const int element = tri_element[f], opposite = tri_opposite[f];
    if (element < 0 || opposite < 0) { atomicExch(invalid_anchor, 1); return; }
    const int nodes[3] = {tri_node[3 * f], tri_node[3 * f + 1], tri_node[3 * f + 2]};
    if (nodes[0] < 0 || nodes[1] < 0 || nodes[2] < 0) { atomicExch(invalid_anchor, 1); return; }
    const KeyType* connectivity[4] = {c0, c1, c2, c3};
    RealType coordinates[4][3];
    int opposite_index = -1;
    for (int k = 0; k < 4; ++k)
    {
        const int node = int(connectivity[k][element]);
        coordinates[k][0] = node_x[node];
        coordinates[k][1] = node_y[node];
        coordinates[k][2] = node_z[node];
        if (node == opposite) opposite_index = k;
    }
    if (opposite_index < 0) { atomicExch(invalid_anchor, 1); return; }
    RealType determinant, gradient[4][3];
    outlet_tet_gradient(coordinates, determinant, gradient);
    const RealType coefficient = coefficient_node
        ? boundaryFaceCoefficient(coefficient_node[nodes[0]], coefficient_node[nodes[1]],
                                  coefficient_node[nodes[2]])
        : coefficient_scalar;
    const RealType area[3] = {area_x[f], area_y[f], area_z[f]};
    // Frozen trace and projected gradient leave only the opposite pressure unknown in this flux.
    const RealType entry = rho_over_dt * outlet_sample_pressure_derivative(
        area, gradient[opposite_index], coefficient);
    const int column = node_to_dof[opposite];
    for (int r = 0; r < 3; ++r)
    {
        const int node = nodes[r];
        if (ownership[node] != 1) continue;
        const int row = node_to_dof[node];
        // Row ownership determines expected writes; a shared facet need not supply three here.
        if (row < 0 || row >= num_owned_dofs || column < 0 || column >= num_total_dofs)
        {
            atomicExch(invalid_anchor, 1);
            continue;
        }
        const int index = fem::findColumnIndex(col_ind, row_ptr[row], row_ptr[row + 1], column);
        if (index < 0) atomicExch(invalid_anchor, 1);
        else atomicAdd(&values[index], entry);
    }
}

// Linearized convection block C for --implicit-advection (tet; the hex form follows).
//   C_ij = int N_i (a . grad N_j) = (V/4) * (a . grad N_j)
// with a = element-mean u^n. On a linear tet a.gradN_j is constant over the
// element and int N_i = V/4, so the quadrature is exact -- this is the same
// consistent-Galerkin form the coupled momentum block uses
// (mars_coupled_model_operator.cu, assembleMomentumKernel).
// C is NOT symmetric: rows carry the same value for every i, columns differ.
// Dirichlet rows are SKIPPED: BC enforcement already made them identity rows,
// and this kernel re-runs every step, so touching them would destroy the BC.
// Dirichlet COLUMNS are kept -- the Dirichlet row is an identity row with
// b = target, so the solve carries the exact boundary value into C_ij*u_j and
// no separate lift term is needed for the convective part.
template<typename KeyType, typename RealType>
__global__ void assembleConvectionTetKernel(
    const KeyType* c0, const KeyType* c1, const KeyType* c2, const KeyType* c3,
    const RealType* nodeX, const RealType* nodeY, const RealType* nodeZ,
    const RealType* un, const RealType* vn, const RealType* wn,
    const int* nodeToDof, const uint8_t* ownership, const uint8_t* isBdryDof,
    const int* rowPtr, const int* colInd, int numOwnedDofs,
    RealType nu, RealType dt, int supgOn,
    RealType* vals, size_t numElem)
{
    size_t e = blockIdx.x * blockDim.x + threadIdx.x;
    if (e >= numElem) return;
    const KeyType* cc[4] = {c0, c1, c2, c3};
    KeyType n[4];
    for (int i = 0; i < 4; ++i) n[i] = cc[i][e];
    RealType coords[4][3];
    for (int i = 0; i < 4; ++i) {
        coords[i][0] = nodeX[n[i]];
        coords[i][1] = nodeY[n[i]];
        coords[i][2] = nodeZ[n[i]];
    }
    RealType det, dNdx[4][3];
    Tet4CVFEM::jacobian_and_dNdx<RealType>(coords, det, dNdx);
    RealType vol = det / RealType(6);
    if (!(vol > RealType(0))) return;
    RealType qV = vol * RealType(0.25);

    RealType ax = 0, ay = 0, az = 0;
    for (int i = 0; i < 4; ++i) { ax += un[n[i]]; ay += vn[n[i]]; az += wn[n[i]]; }
    ax *= RealType(0.25); ay *= RealType(0.25); az *= RealType(0.25);

    RealType aDotG[4];
    for (int j = 0; j < 4; ++j)
        aDotG[j] = ax * dNdx[j][0] + ay * dNdx[j][1] + az * dNdx[j][2];

    RealType cj[4];
    for (int j = 0; j < 4; ++j) cj[j] = qV * aDotG[j];

    // SUPG streamline term tau*(a.grad N_i)(a.grad N_j)*vol. Plain Galerkin
    // convection has EXACTLY zero row sum (sum_j grad N_j == 0 on P1), so it
    // contributes no diagonal at all. Once |C| overtakes the mass block --
    // which happens above CFL ~ 1.5, the whole point of implicit advection --
    // the matrix loses diagonal dominance and a Jacobi-preconditioned GMRES
    // stagnates (measured: 2000 iters, residual 1.0 -> 0.43). This term is
    // symmetric positive-definite, so it restores that dominance, and it is
    // the FEM form of upwinding, so it also kills the high-Peclet wiggles.
    RealType tau = 0;
    if (supgOn) {
        RealType amag = sqrt(ax * ax + ay * ay + az * az);
        if (amag > RealType(1e-30)) {
            // sum_i |a.grad N_i| is exactly 2|a|/h with h measured ALONG the
            // streamline, so it already IS tau's advective term -- no separate
            // element length needed.
            RealType g = 0;
            for (int i = 0; i < 4; ++i) g += fabs(aDotG[i]);
            if (g > RealType(0)) {
                RealType hs   = RealType(2) * amag / g;
                RealType tTr  = RealType(2) / dt;              // transient limit
                RealType tDif = RealType(4) * nu / (hs * hs);  // diffusive limit
                tau = RealType(1) / sqrt(tTr * tTr + g * g + tDif * tDif);
            }
        }
    }

    for (int i = 0; i < 4; ++i) {
        if (ownership[n[i]] != 1) continue;
        int dofI = nodeToDof[n[i]];
        if (dofI < 0 || dofI >= numOwnedDofs) continue;
        if (isBdryDof[dofI]) continue;
        int rs = rowPtr[dofI], re = rowPtr[dofI + 1];
        for (int j = 0; j < 4; ++j) {
            int dofJ = nodeToDof[n[j]];
            if (dofJ < 0) continue;
            RealType v = cj[j];
            if (tau > RealType(0)) v += tau * vol * aDotG[i] * aDotG[j];
            fem::atomicAddSparseEntry(vals, colInd, rs, re, dofJ, v);
        }
    }
}

// The hex (Q1) form of assembleConvectionTetKernel, the same discretisation:
//   C_ij = int N_i (a . grad N_j),   S_ij = tau int (a . grad N_i)(a . grad N_j),
// with a = the element mean of u^n and tau from g = sum_i |a . grad N_i| at the
// centre (2|a|/h along the streamline, as on the tet). 2x2x2 Gauss: exact for C
// and S on a parallelepiped. Dirichlet rows skipped, columns kept (see above).
template<typename KeyType, typename RealType>
__global__ void assembleConvectionHexKernel(
    const KeyType* c0, const KeyType* c1, const KeyType* c2, const KeyType* c3,
    const KeyType* c4, const KeyType* c5, const KeyType* c6, const KeyType* c7,
    const RealType* nodeX, const RealType* nodeY, const RealType* nodeZ,
    const RealType* un, const RealType* vn, const RealType* wn,
    const int* nodeToDof, const uint8_t* ownership, const uint8_t* isBdryDof,
    const int* rowPtr, const int* colInd, int numOwnedDofs,
    RealType nu, RealType dt, int supgOn,
    RealType* vals, size_t numElem)
{
    size_t e = blockIdx.x * blockDim.x + threadIdx.x;
    if (e >= numElem) return;
    const KeyType* cc[8] = {c0, c1, c2, c3, c4, c5, c6, c7};
    KeyType n[8];
    for (int i = 0; i < 8; ++i) n[i] = cc[i][e];
    RealType coords[8][3];
    RealType ax = 0, ay = 0, az = 0;
    for (int i = 0; i < 8; ++i)
    {
        coords[i][0] = nodeX[n[i]];
        coords[i][1] = nodeY[n[i]];
        coords[i][2] = nodeZ[n[i]];
        ax += un[n[i]];
        ay += vn[n[i]];
        az += wn[n[i]];
    }
    ax *= RealType(0.125);
    ay *= RealType(0.125);
    az *= RealType(0.125);

    RealType N[8], dNdx[8][3], aDotG[8];
    RealType tau = 0;
    if (supgOn)
    {
        const RealType centre[3] = {0, 0, 0};
        if (!(fem::hexBasisGradients<RealType>(coords, centre, N, dNdx) > RealType(0))) return;
        RealType amag = sqrt(ax * ax + ay * ay + az * az);
        if (amag > RealType(1e-30))
        {
            RealType g = 0;
            for (int i = 0; i < 8; ++i) g += fabs(ax * dNdx[i][0] + ay * dNdx[i][1] + az * dNdx[i][2]);
            if (g > RealType(0))
            {
                RealType hs   = RealType(2) * amag / g;
                RealType tTr  = RealType(2) / dt;              // transient limit
                RealType tDif = RealType(4) * nu / (hs * hs);  // diffusive limit
                tau = RealType(1) / sqrt(tTr * tTr + g * g + tDif * tDif);
            }
        }
    }

    RealType c[8][8];
    for (int i = 0; i < 8; ++i)
        for (int j = 0; j < 8; ++j) c[i][j] = 0;
    const RealType gp = RealType(0.577350269189625764509148780502);
    for (int q = 0; q < 8; ++q)
    {
        const RealType xi[3] = {(q & 1) ? gp : -gp, (q & 2) ? gp : -gp, (q & 4) ? gp : -gp};
        const RealType det   = fem::hexBasisGradients<RealType>(coords, xi, N, dNdx);
        if (!(det > RealType(0))) return;   // unreachable: setup refuses such a hex (validateHexGeometry)
        for (int j = 0; j < 8; ++j) aDotG[j] = ax * dNdx[j][0] + ay * dNdx[j][1] + az * dNdx[j][2];
        for (int i = 0; i < 8; ++i)
            for (int j = 0; j < 8; ++j) c[i][j] += det * (N[i] + tau * aDotG[i]) * aDotG[j];
    }

    for (int i = 0; i < 8; ++i)
    {
        if (ownership[n[i]] != 1) continue;
        int dofI = nodeToDof[n[i]];
        if (dofI < 0 || dofI >= numOwnedDofs) continue;
        if (isBdryDof[dofI]) continue;
        int rs = rowPtr[dofI], re = rowPtr[dofI + 1];
        for (int j = 0; j < 8; ++j)
        {
            int dofJ = nodeToDof[n[j]];
            if (dofJ < 0) continue;
            fem::atomicAddSparseEntry(vals, colInd, rs, re, dofJ, c[i][j]);
        }
    }
}

template<typename KeyType, typename RealType>
__global__ void assembleDDTPerNodeKernelTet(const KeyType* c0, const KeyType* c1,
                                            const KeyType* c2, const KeyType* c3,
                                            const RealType* areaVecX,
                                            const RealType* areaVecY,
                                            const RealType* areaVecZ,
                                            const KeyType* nodeToElemOffsets,
                                            const KeyType* nodeToElemList,
                                            const int* nodeToDof,
                                            const uint8_t* ownership,
                                            const RealType* lumpedMassNode,
                                            const int* rowPtr,
                                            const int* colInd,
                                            int numOwnedDofs,
                                            RealType* values,
                                            size_t numNodes)
{
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= numNodes) return;
    if (ownership[i] != 1) return;
    int dofI = nodeToDof[i];
    if (dofI < 0 || dofI >= numOwnedDofs) return;

    RealType vi = lumpedMassNode[i];
    if (!(vi > RealType(0))) return;
    RealType invVi = RealType(1) / vi;

    constexpr int nodeFaces[4][3] = { {0,2,3}, {0,1,4}, {1,2,5}, {3,4,5} };

    // MAX_FACES bounds the raw incident-FACE count (one record per element*face
    // touching i). buildDDTSparsityTet bounds distinct NEIGHBOUR DOFs at 48;
    // the two cap different quantities, but both exceed realistic tet valence
    // (1-ring ~20-30, faces ~60-90). If a pathological node exceeded the 48
    // neighbour cap, the sparsity would lack a column this kernel writes and
    // atomicAddSparseEntry would silently drop it -> the [DDT-health] check and
    // MARS_DDT_PROBE_DIFF would flag the resulting mismatch.
    constexpr int MAX_FACES = ElemTraits<TetTag>::MaxFacesPerNode;
    int      incCount = 0;
    KeyType  incOtherNode[MAX_FACES];
    int      incOtherDof[MAX_FACES];
    RealType incAx[MAX_FACES], incAy[MAX_FACES], incAz[MAX_FACES];
    int8_t   incSigma[MAX_FACES];

    KeyType eStart = nodeToElemOffsets[i];
    KeyType eEnd   = nodeToElemOffsets[i + 1];
    for (KeyType ep = eStart; ep < eEnd; ++ep)
    {
        KeyType e = nodeToElemList[ep];
        KeyType en[4] = {c0[e], c1[e], c2[e], c3[e]};
        int iLocal = -1;
        #pragma unroll
        for (int k = 0; k < 4; ++k) if (en[k] == (KeyType)i) iLocal = k;
        if (iLocal < 0) continue;

        #pragma unroll
        for (int gi = 0; gi < 3; ++gi)
        {
            if (incCount >= MAX_FACES) break;
            int gFace = nodeFaces[iLocal][gi];
            int gL_local = d_tetLRSCV[gFace * 2];
            int gR_local = d_tetLRSCV[gFace * 2 + 1];
            int sigma = (iLocal == gL_local) ? +1 : -1;
            int otherLocal = (iLocal == gL_local) ? gR_local : gL_local;
            KeyType otherNode = en[otherLocal];
            size_t off = e * 6 + gFace;

            incOtherNode[incCount] = otherNode;
            incOtherDof[incCount]  = nodeToDof[otherNode];
            incAx[incCount]        = areaVecX[off];
            incAy[incCount]        = areaVecY[off];
            incAz[incCount]        = areaVecZ[off];
            incSigma[incCount]     = int8_t(sigma);
            incCount++;
        }
    }

    int rs_i = rowPtr[dofI];
    int re_i = rowPtr[dofI + 1];

    for (int g = 0; g < incCount; ++g)
    {
        RealType agx = incAx[g], agy = incAy[g], agz = incAz[g];
        int sg_i = incSigma[g];
        KeyType otherG_node = incOtherNode[g];
        int otherG_dof = -1;
        int rs_og = 0, re_og = 0;
        if (ownership[otherG_node] == 1)
        {
            otherG_dof = nodeToDof[otherG_node];
            if (otherG_dof >= 0 && otherG_dof < numOwnedDofs)
            {
                rs_og = rowPtr[otherG_dof];
                re_og = rowPtr[otherG_dof + 1];
            }
            else otherG_dof = -1;
        }

        for (int f = 0; f < incCount; ++f)
        {
            RealType dot   = agx * incAx[f] + agy * incAy[f] + agz * incAz[f];
            RealType scale = RealType(0.25) * dot * invVi;
            int sf_i = incSigma[f];
            int otherF_dof = incOtherDof[f];
            RealType base = RealType(sg_i) * RealType(sf_i) * scale;
            fem::atomicAddSparseEntry(values, colInd, rs_i, re_i, dofI,  base);
            if (otherF_dof >= 0)
                fem::atomicAddSparseEntry(values, colInd, rs_i, re_i, otherF_dof, -base);
            if (otherG_dof >= 0)
            {
                fem::atomicAddSparseEntry(values, colInd, rs_og, re_og, dofI, -base);
                if (otherF_dof >= 0)
                    fem::atomicAddSparseEntry(values, colInd, rs_og, re_og, otherF_dof, base);
            }
        }
    }
}

// Divide accumulator by V; write to per-node output (kept node-indexed for the
// predictor/corrector apply, which iterates over nodes).
template<typename RealType>
__global__ void normalizeGradientPerNodeKernel(const RealType* gxAccNode,
                                               const RealType* gyAccNode,
                                               const RealType* gzAccNode,
                                               const RealType* lumpedMassNode,  // per-NODE, sized nodeCount (halo-synced)
                                               const int* /*nodeToDof*/,        // kept for ABI; unused
                                               const uint8_t* ownership,
                                               RealType* gx,
                                               RealType* gy,
                                               RealType* gz,
                                               size_t numNodes)
{
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= numNodes) return;
    if (ownership[i] != 1) { gx[i] = gy[i] = gz[i] = RealType(0); return; }
    // Index per-NODE mass directly: works for cross-rank periodic slaves
    // whose nodeToDof was redirected to a ghost DOF (out of d_mass bounds).
    RealType m = lumpedMassNode[i];
    if (m == RealType(0)) { gx[i] = gy[i] = gz[i] = RealType(0); return; }
    RealType invV = RealType(1) / m;
    gx[i] = gxAccNode[i] * invV;
    gy[i] = gyAccNode[i] * invV;
    gz[i] = gzAccNode[i] * invV;
}

// =============================================================================
// Divergence scatter (B.3 pattern): integrates SCS-face fluxes
// v_f . A_f into the L slot, -v_f . A_f into the R slot. Used in step 3 to
// build the pressure-Poisson RHS: b = (rho/dt) * div(u**) * V * sign? Below
// we keep the scatter in the un-normalized accumulator form because the RHS
// for the Poisson system is the integrated source f*V_i (lumped), which is
// exactly what the un-normalized accumulator already is when multiplied by
// the constant (rho/dt). Skipping the normalize-then-multiply-by-V cancels out.
// =============================================================================

template<typename KeyType, typename RealType, typename ElementTag = HexTag>
__global__ void computeDivergencePerNodeKernel(const KeyType* c0, const KeyType* c1,
                                               const KeyType* c2, const KeyType* c3,
                                               const KeyType* c4, const KeyType* c5,
                                               const KeyType* c6, const KeyType* c7,
                                               const RealType* vx,
                                               const RealType* vy,
                                               const RealType* vz,
                                               const RealType* areaVecX,
                                               const RealType* areaVecY,
                                               const RealType* areaVecZ,
                                               RealType* divAccNode,
                                               size_t startElem,
                                               size_t numLocal)
{
    size_t k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= numLocal) return;
    size_t e = startElem + k;
    constexpr int NPE = ElemTraits<ElementTag>::NodesPerElem;
    constexpr int NSCS = ElemTraits<ElementTag>::ScsPerElem;
    const KeyType* cc[8] = {c0, c1, c2, c3, c4, c5, c6, c7};
    KeyType n[NPE];
    for (int i = 0; i < NPE; ++i) n[i] = cc[i][e];

    #pragma unroll
    for (int ip = 0; ip < NSCS; ++ip)
    {
        int nodeL, nodeR; scsLR<ElementTag>(ip, nodeL, nodeR);
        KeyType iL = n[nodeL];
        KeyType iR = n[nodeR];

        RealType vfx = RealType(0.5) * (vx[iL] + vx[iR]);
        RealType vfy = RealType(0.5) * (vy[iL] + vy[iR]);
        RealType vfz = RealType(0.5) * (vz[iL] + vz[iR]);

        size_t off = e * NSCS + ip;
        RealType flow = vfx * areaVecX[off] + vfy * areaVecY[off] + vfz * areaVecZ[off];

        atomicAdd(&divAccNode[iL], +flow);
        atomicAdd(&divAccNode[iR], -flow);
    }
}

// =============================================================================
// Rhie-Chow corrected divergence kernel for periodic Q1-Q1 CVFEM. Same as
// computeDivergencePerNodeKernel but adds the Rhie-Chow pressure-velocity
// coupling correction at each SCS face:
//
//   mdot_RC = avg(u) . A - tau * (p_R - p_L) * |A|^2 / (A . dx)
//                        + tau * avg(grad_p) . A
//
// The middle term is the "compact" face-gradient stencil; the third is the
// "smooth" nodal-gradient average. Their difference IS the Rhie-Chow
// stabilization that suppresses pressure-velocity decoupling on co-located
// grids. The formula matches Nalu-Wind's MdotEdgeAlg and OpenFOAM's PISO
// pEqn.flux() construction.
//
// tau ~ dt/rho for explicit Chorin; for more accurate variants, use the
// inverse momentum-matrix diagonal 1/A_diag (the SIMPLE/PISO weight).
// =============================================================================

template<typename KeyType, typename RealType, typename ElementTag = HexTag>
__global__ void computeDivergenceRhieChowKernel(const KeyType* c0, const KeyType* c1,
                                                const KeyType* c2, const KeyType* c3,
                                                const KeyType* c4, const KeyType* c5,
                                                const KeyType* c6, const KeyType* c7,
                                                const RealType* vx,
                                                const RealType* vy,
                                                const RealType* vz,
                                                const RealType* p,
                                                const RealType* gradPx,
                                                const RealType* gradPy,
                                                const RealType* gradPz,
                                                const RealType* nodeX,
                                                const RealType* nodeY,
                                                const RealType* nodeZ,
                                                const RealType* areaVecX,
                                                const RealType* areaVecY,
                                                const RealType* areaVecZ,
                                                RealType tauRC,
                                                RealType* divAccNode,
                                                size_t startElem,
                                                size_t numLocal)
{
    size_t k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= numLocal) return;
    size_t e = startElem + k;
    constexpr int NPE = ElemTraits<ElementTag>::NodesPerElem;
    constexpr int NSCS = ElemTraits<ElementTag>::ScsPerElem;
    const KeyType* cc[8] = {c0, c1, c2, c3, c4, c5, c6, c7};
    KeyType n[NPE];
    for (int i = 0; i < NPE; ++i) n[i] = cc[i][e];

    #pragma unroll
    for (int ip = 0; ip < NSCS; ++ip)
    {
        int nodeL, nodeR; scsLR<ElementTag>(ip, nodeL, nodeR);
        KeyType iL = n[nodeL];
        KeyType iR = n[nodeR];

        // Standard average face velocity.
        RealType vfx = RealType(0.5) * (vx[iL] + vx[iR]);
        RealType vfy = RealType(0.5) * (vy[iL] + vy[iR]);
        RealType vfz = RealType(0.5) * (vz[iL] + vz[iR]);

        size_t off = e * NSCS + ip;
        RealType Ax = areaVecX[off];
        RealType Ay = areaVecY[off];
        RealType Az = areaVecZ[off];

        RealType flow = vfx * Ax + vfy * Ay + vfz * Az;

        // Node-pair geometry: dx = position(R) - position(L)
        RealType dx = nodeX[iR] - nodeX[iL];
        RealType dy = nodeY[iR] - nodeY[iL];
        RealType dz = nodeZ[iR] - nodeZ[iL];

        RealType asq  = Ax * Ax + Ay * Ay + Az * Az;
        RealType axdx = Ax * dx + Ay * dy + Az * dz;

        // CHORIN Rhie-Chow: compact-pressure-gradient term ONLY.
        //
        // In a Chorin projection, the predictor `u** = u^n + dt*adv - dt*grad(p^n)/rho`
        // has already subtracted the smooth nodal grad(p^n) from velocity, so
        // div(u**) already implicitly includes the smooth-gradient pressure
        // contribution. The Nalu/OpenFOAM RC formula `-compact + smooth` is
        // appropriate for SIMPLE/PISO loops where the predicted velocity
        // u* = HbyA does NOT yet contain grad p. Applying that form to a
        // post-predictor u** double-counts the smooth contribution and
        // produces catastrophic divergence (verified empirically).
        //
        // The Code_Saturne `arak`-only form and the OpenFOAM `phi = phiHbyA
        // - pEqn.flux()` pattern both use the compact term alone:
        //
        //   mdot_RC = avg(u**)*A - tau * (p_R - p_L) * |A|^2 / (A.dx)
        //
        // This subtracts only the compact-vs-smooth DISCREPANCY (which is
        // exactly the checkerboard-mode amplitude when p oscillates by sign
        // at adjacent nodes), leaving smooth pressure fields unaffected.
        if (fabs(axdx) > RealType(1e-30))
        {
            RealType compact = tauRC * (p[iR] - p[iL]) * asq / axdx;
            flow += -compact;
        }
        (void)gradPx; (void)gradPy; (void)gradPz;  // preserved for future variants

        atomicAdd(&divAccNode[iL], +flow);
        atomicAdd(&divAccNode[iR], -flow);
    }
}

// Normalized divergence (V_i^{-1} * sum), per node. Used for the div_max
// diagnostic only -- the Poisson RHS uses the un-normalized accumulator.
template<typename RealType>
__global__ void normalizeDivergencePerNodeKernel(const RealType* divAccNode,
                                                 const RealType* lumpedMassNode,  // per-NODE, sized nodeCount
                                                 const int* /*nodeToDof*/,
                                                 const uint8_t* ownership,
                                                 RealType* divU,
                                                 size_t numNodes)
{
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= numNodes) return;
    if (ownership[i] != 1) { divU[i] = RealType(0); return; }
    RealType m = lumpedMassNode[i];
    if (m == RealType(0)) { divU[i] = RealType(0); return; }
    divU[i] = divAccNode[i] / m;
}

// =============================================================================
// Predictor / corrector apply kernels.
// =============================================================================

// Predictor: q* = q^n + dt * dqdtNode / V - dt * (1/rho) * gradPnq on interior;
// on boundary, snap to qTarget (so the implicit RHS lifts it without drift).
// dqdtNode contains the per-node UN-normalized flux sum from the advection
// scatter; we divide by V here (no separate normalize step). gradPnq is the
// per-node gradient component (already V-normalized by the gradient kernel).
template<typename RealType>
__global__ void applyPredictorPerNodeKernel(RealType* qStar,
                                            const RealType* qN,
                                            const RealType* dqdtNode,
                                            const RealType* gradPnq,
                                            const RealType* lumpedMass,
                                            const RealType* /*lumpedMassNode*/,  // unused; kept for ABI
                                            const RealType* qTarget,
                                            const uint8_t* isBdryDof,
                                            const uint8_t* isOpenFaceNode,  // FIX-B: null unless pumpDp>0
                                            const int* nodeToDof,
                                            const uint8_t* ownership,
                                            RealType dt,
                                            RealType invRho,
                                            RealType bodyForce,
                                            size_t numNodes,
                                            int numOwnedDofs)
{
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= numNodes) return;
    if (ownership[i] != 1) return;
    int dof = nodeToDof[i];
    if (dof < 0 || dof >= numOwnedDofs) return;

    if (isBdryDof[dof])
    {
        qStar[i] = qTarget[i];
        return;
    }
    // FIX-B open-face momentum closure: at a pressure-driven opening the node is
    // intentionally OUT of d_isBdryDof so its velocity stays free. But its
    // gradPnq = M^-1 D^T p is a one-cell jump (p clamped to the head, interior
    // ~0) -> ~head/h, a numerical artifact of the Dirichlet clamp, not the
    // physical interior pressure gradient. Feeding it into the momentum update
    // injects a dt*invRho*(head/h) velocity kick that detonates once the head
    // crosses ~1e4. Drop the pressure-gradient term HERE only; the node is still
    // driven by advection + the interior gradient one cell in (which IS the
    // physical pump drive), so through-flow is preserved. The head enters
    // physically through the pressure Poisson Dirichlet, not this kick.
    RealType gP = (isOpenFaceNode && isOpenFaceNode[i]) ? RealType(0) : gradPnq[i];
    RealType V = lumpedMass[dof];
    // BDF1: u* = u^n + dt*(-adv/V - invRho*grad p + invRho*f) (interior only)
    qStar[i] = qN[i] + dt * dqdtNode[i] / V
                    - dt * invRho * gP
                    + dt * invRho * bodyForce;
}

// BDF2 + EXT2 predictor: 3-point backward time derivative + Adams-Bashforth-
// style extrapolation 2 N(u^n) - N(u^(n-1)) for advection.
//   u* = (4/3) u^n - (1/3) u^(n-1)
//        + (2 dt / 3) * [ (2 N_n - N_nm1)/V - invRho * grad p^n ]
// Implements the Karniadakis-Israeli-Orszag stencil also used by deal.II
// step-35, MFEM-Navier, and NekRS.
template<typename RealType>
__global__ void applyPredictorBdf2PerNodeKernel(RealType* qStar,
                                                const RealType* qN,
                                                const RealType* qNm1,
                                                const RealType* dqdtNode_n,
                                                const RealType* dqdtNode_nm1,
                                                const RealType* gradPnq,
                                                const RealType* lumpedMass,
                                                const RealType* qTarget,
                                                const uint8_t* isBdryDof,
                                                const uint8_t* isOpenFaceNode,  // FIX-B: null unless pumpDp>0
                                                const int* nodeToDof,
                                                const uint8_t* ownership,
                                                RealType dt,
                                                RealType invRho,
                                                RealType bodyForce,
                                                size_t numNodes,
                                                int numOwnedDofs)
{
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= numNodes) return;
    if (ownership[i] != 1) return;
    int dof = nodeToDof[i];
    if (dof < 0 || dof >= numOwnedDofs) return;
    if (isBdryDof[dof])
    {
        qStar[i] = qTarget[i];
        return;
    }
    // FIX-B open-face momentum closure (see applyPredictorPerNodeKernel): drop
    // the spurious head/h gradient kick at the open face; interior gradient
    // (the real drive) is untouched.
    RealType gP      = (isOpenFaceNode && isOpenFaceNode[i]) ? RealType(0) : gradPnq[i];
    RealType V       = lumpedMass[dof];
    RealType adv_ext = RealType(2) * dqdtNode_n[i] - dqdtNode_nm1[i];
    RealType coef    = RealType(2) * dt / RealType(3);
    // BDF2 + EXT2 with body-force source: KIO stencil + coef*invRho*f.
    qStar[i] = (RealType(4) / RealType(3)) * qN[i]
             - (RealType(1) / RealType(3)) * qNm1[i]
             + coef * (adv_ext / V - invRho * gP + invRho * bodyForce);
}

// Corrector: q^{n+1} = q** - (dt/rho) (grad phi)_q on interior; snap to
// qTarget on boundary (Dirichlet velocity unchanged by the corrector since
// grad(phi).n = 0 is enforced on impermeable walls -- here we just lock it).
template<typename RealType>
__global__ void applyCorrectorPerNodeKernel(RealType* q,
                                            const RealType* qStarStar,
                                            const RealType* gradPhiq,
                                            const RealType* qTarget,
                                            const uint8_t* isBdryDof,
                                            const uint8_t* isOpenFaceNode,  // FIX-B: null unless pumpDp>0
                                            const int* nodeToDof,
                                            const uint8_t* ownership,
                                            RealType dt,
                                            RealType invRho,
                                            size_t numNodes,
                                            int numOwnedDofs)
{
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= numNodes) return;
    if (ownership[i] != 1) return;
    int dof = nodeToDof[i];
    if (dof < 0 || dof >= numOwnedDofs) return;

    if (isBdryDof[dof])
    {
        q[i] = qTarget[i];
        return;
    }
    // FIX-B open-face momentum closure (see applyPredictorPerNodeKernel): grad(phi)
    // at the clamped open face carries the same one-cell-jump artifact as grad(p);
    // drop it here too so the secondary corrector kick can't re-open the loop.
    RealType gPhi = (isOpenFaceNode && isOpenFaceNode[i]) ? RealType(0) : gradPhiq[i];
    q[i] = qStarStar[i] - dt * invRho * gPhi;
}

// FIX-B #3 (pressureInletOutletVelocity): the open-face velocity must NOT keep a
// free tangential DOF -- that floating mode feeds the dP>=1e4 runaway. After the
// per-component predictor/corrector has written q at the open nodes, project the
// node velocity onto its OUTWARD face normal: q <- (q.n_hat) n_hat, tangential->0.
// n_hat = areaVec/|areaVec| (inlet+outlet are disjoint node sets, so summing the
// two area-vec arrays gives one branchless normal -- the other is zero there).
// Runs over ALL nodes incl. ghosts: the normal is owner-complete and the op is
// node-local + idempotent, so ghosts get the same projected value the owner does.
template<typename RealType>
__global__ void projectOpenFaceNormalKernel(RealType* u, RealType* v, RealType* w,
                                            const RealType* inAx, const RealType* inAy, const RealType* inAz,
                                            const RealType* outAx, const RealType* outAy, const RealType* outAz,
                                            const uint8_t* isOpenFaceNode,
                                            size_t numNodes)
{
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= numNodes) return;
    if (!isOpenFaceNode[i]) return;
    RealType ax = inAx[i] + outAx[i];
    RealType ay = inAy[i] + outAy[i];
    RealType az = inAz[i] + outAz[i];
    RealType len2 = ax*ax + ay*ay + az*az;
    if (len2 <= RealType(0)) return;            // degenerate: leave free (fallback)
    RealType inv = rsqrt(len2);
    RealType nx = ax*inv, ny = ay*inv, nz = az*inv;
    RealType un = u[i]*nx + v[i]*ny + w[i]*nz;
    u[i] = un * nx;  v[i] = un * ny;  w[i] = un * nz;
}

// Pressure update: p^{n+1} = p^n + phi on owned nodes (Chorin incremental).
// Ghosts are refreshed by an explicit halo exchange afterward.
template<typename RealType>
__global__ void updatePressureKernel(RealType* p,
                                     const RealType* phi,
                                     const int* nodeToDof,
                                     const uint8_t* ownership,
                                     size_t numNodes)
{
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= numNodes) return;
    if (ownership[i] != 1) return;
    int dof = nodeToDof[i];
    if (dof < 0) return;
    p[i] += phi[i];
}

// =============================================================================
// RHS builders for the implicit solves.
// =============================================================================

// Velocity implicit RHS: b[dof] = (M[dof]/dt) * qStar[node(dof)] on owned
// nodes. Same shape as mars_amr_advdiff's buildRhsFromTimeNKernel; called
// three times (one per component) with the appropriate qStar.
template<typename RealType>
__global__ void buildVelocityImplicitRhsKernel(const RealType* qStar,
                                               const int* nodeToDof,
                                               const uint8_t* ownership,
                                               const RealType* mass,
                                               RealType invDt,
                                               RealType* rhs,
                                               size_t numNodes,
                                               int numOwnedDofs)
{
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= numNodes) return;
    if (ownership[i] != 1) return;
    int dof = nodeToDof[i];
    // dof can be >= numOwnedDofs when periodic DOF collapse redirected a
    // cross-rank slave onto the master's ghost DOF on this rank. The master
    // rank assembles the matching b[master_owned] from its periodic-image
    // halo elements, so skipping here is correct (no contribution lost).
    if (dof < 0 || dof >= numOwnedDofs) return;
    rhs[dof] = mass[dof] * invDt * qStar[i];
}

// Pressure RHS from the un-normalized divergence accumulator: the per-node
// scatter sum IS the integrated flux (no extra /V).
//
// Sign convention: CvfemHexAssembler::assembleFull's K is the discrete operator
// for -Laplacian (see mars_amr_poisson / mars_cvfem_poisson: "Solve -Δu = f").
// The continuous projection equation is +Lap(phi) = (rho/dt) div(u**), so the
// discrete system is K phi = -(rho/dt) * div(u**)_lumped. divAccNode[i] is the
// lumped integral V_i * div(u**)_i, so rhs[dof] = -coef * divAccNode[i].
template<typename RealType>
__global__ void buildPressureRhsKernel(const RealType* divAccNode,
                                       const int* nodeToDof,
                                       const uint8_t* ownership,
                                       RealType coef,        // = rho / dt
                                       RealType* rhs,
                                       size_t numNodes,
                                       int numOwnedDofs)
{
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= numNodes) return;
    if (ownership[i] != 1) return;
    int dof = nodeToDof[i];
    if (dof < 0 || dof >= numOwnedDofs) return;
    rhs[dof] = -coef * divAccNode[i];
}

// FIX 1: add the opening (inlet/outlet) boundary surface flux to divAccNode.
// The interior SCS scatter integrates only the INTERIOR median-dual faces, so the
// exterior opening face of a boundary node's dual cell is missing from divAccNode.
// Here we add the missing Gauss boundary term: divAccNode[i] += u[i] . areaVec[i],
// where areaVec is the per-node OUTWARD opening area-vector (zero off the set, its
// magnitude = the node's share of the opening area). u . areaVec_outward is the
// outward volumetric flux through that share -- negative for the inward inlet jet
// (a source into the dual cell), positive for the outlet (a sink) -- which is the
// SAME sign convention as the interior scatter (positive divAccNode = net outflow)
// and the SAME raw volumetric-flux units (NOT pre-multiplied by rho/dt; the RHS
// coef does that). Adding it is not a double-count: no scsLR pair covers the
// exterior face. One thread per node; only owned nodes contribute (off-set nodes
// have a zero area-vector so they add nothing even if visited).
//
// The velocity here is the PRESCRIBED opening velocity (a single global constant
// (Upx,Upy,Upz)), NOT the solved field. The inlet uses Uinf*globalInletDir and the
// outlet uses outletU*globalOutletDir; because the per-node area-vectors sum to the
// global aIn/aOut and the directions are the SAME global vectors, the inlet term
// sums to -Q_in and the outlet term to +Q_out=+Q_in (mass-conserving outlet), so
// the two cancel EXACTLY (bit-level) at every step including step0. That keeps the
// single-pin Neumann pressure system compatible -- no one-sided step0 imbalance,
// hence no FIX-1 blowup. (Using the solved u** left the outlet ~0 at step0, so only
// the inlet source was added -> sum != 0 -> incompatible -> phi=1e36.)
template<typename RealType>
__global__ void addOpeningFluxSourceKernel(RealType Upx,
                                           RealType Upy,
                                           RealType Upz,
                                           const RealType* aVecX,
                                           const RealType* aVecY,
                                           const RealType* aVecZ,
                                           const uint8_t* ownership,
                                           RealType* divAccNode,
                                           size_t numNodes)
{
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= numNodes) return;
    if (ownership[i] != 1) return;
    divAccNode[i] += Upx * aVecX[i] + Upy * aVecY[i] + Upz * aVecZ[i];
}

// Consistent-quadrature opening flux for the FEM-projection path. wIn/wOut hold
// the exact P1 boundary integral oint(N_i u.n dA) per node at FULL strength
// (built once by the driver from the opening triangles). scaleIn = live inlet
// ramp (s.Uinf/s.uinfBase); scaleOut = the outlet rescale that makes the net
// source exactly zero (same role as oScale in the lumped path).
template<typename RealType>
__global__ void addConsistentOpeningFluxKernel(RealType scaleIn,
                                               RealType scaleOut,
                                               const RealType* wIn,
                                               const RealType* wOut,
                                               const uint8_t* ownership,
                                               RealType* divAccNode,
                                               size_t numNodes)
{
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= numNodes) return;
    if (ownership[i] != 1) return;
    divAccNode[i] += scaleIn * wIn[i] + scaleOut * wOut[i];
}

// SCS/CVFEM counterpart of the FEM opening surface term. A boundary node's
// median-dual control volume is CLIPPED by the domain boundary, and the exterior
// face of that clip lies in NO scsLR pair, so the pairwise scatter can never close
// it. What closes it is the lumped u_i . areaVec_i, with areaVec_i the node's
// OUTWARD share of the opening area -- the boundary term belonging to the
// control-volume test function, NOT the P1 face quadrature the Galerkin path uses.
// Keeping each family's own boundary term is the point; mixing them is what
// amplifies divergence.
//
// Same shape as addOpeningFluxSourceKernel, with the one difference that is the
// whole reason this exists: the velocity is the SOLVED field, read per node,
// instead of one prescribed global vector. That makes it right at a FREE outlet,
// where no prescribed velocity exists at all, and on a curved inlet, where every
// node has its own normal.
//
// Runs AFTER the reverse-halo fold and gates on ownership -- the opposite of the
// FEM facet term, and deliberately. The per-node area-vectors are already
// owner-complete AND published to ghosts (the driver reverse-halo-adds, then
// exchanges), so scattering before the fold would add the complete value again at
// every ghost copy and double-count. Owned-only after the fold visits each global
// node exactly once. Off the openings the area-vectors are zero, so interior and
// wall nodes add nothing; a node cannot be in both sets, and the sum is its total
// outward share either way.
template<typename RealType>
__global__ void addScsOpeningBoundaryDivergenceKernel(const RealType* vx,
                                                      const RealType* vy,
                                                      const RealType* vz,
                                                      const RealType* inAx,
                                                      const RealType* inAy,
                                                      const RealType* inAz,
                                                      const RealType* outAx,
                                                      const RealType* outAy,
                                                      const RealType* outAz,
                                                      const uint8_t* ownership,
                                                      RealType* divAccNode,
                                                      size_t numNodes,
                                                      const uint8_t* skipOutlet = nullptr)
{
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= numNodes) return;
    if (ownership[i] != 1) return;
    // skipOutlet (face flux): the node's outlet flux is the face-flux projection's, added once there.
    const RealType o  = (skipOutlet && skipOutlet[i]) ? RealType(0) : RealType(1);
    const RealType ax = inAx[i] + o * outAx[i];
    const RealType ay = inAy[i] + o * outAy[i];
    const RealType az = inAz[i] + o * outAz[i];
    divAccNode[i] += vx[i] * ax + vy[i] * ay + vz[i] * az;
}

// DOF-indexed solver output -> per-node array. Reused for all velocity solves
// and the pressure solve.
template<typename RealType>
__global__ void scatterDofToNodeKernel(const RealType* sol,
                                       const int* nodeToDof,
                                       RealType* nodeOut,
                                       size_t numNodes)
{
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= numNodes) return;
    int dof = nodeToDof[i];
    if (dof >= 0) nodeOut[i] = sol[dof];
}

// =============================================================================
// Solver kind + Stepper state. All persistent state lives here -- the per-step
// function reads / writes the device vectors in this struct and never allocates
// in the hot path (modulo per-call temporaries for the implicit solves).
// =============================================================================

enum class SolverKind { CG, Hypre };

// Krylov method hint for solveOneComponent. PCG is the default for velocity
// (Avel) and K-path pressure (Apre). GMRES is required for the DDT pressure
// operator (D M^-1 D^T), which is SPSD with a constant null space and is
// rejected by Hypre PCG (error 1). Only consulted when s.solverKind == Hypre;
// the in-house CG path ignores it.
//
// Env MARS_HYPRE_KRYLOV=pcg|gmres (DEBUG ONLY) overrides the caller's hint.
enum class KrylovHint { PCG, GMRES };

// Phase E: matrix-free pressure-Poisson choice.
//   K   -> existing CVFEM stiffness matrix K phi = -(rho/dt) D u**  (Galerkin
//          Laplacian; not discretely D D^T, so D u^{n+1} only decays slowly).
//   DDT -> matrix-free (D M^{-1} D^T) phi = (rho/dt) D u** ; gives exact
//          projection D u^{n+1} = 0 by construction because the corrector's
//          (1/rho) D^T phi cancels D u** algebraically through that operator.
// PressureSolveKind:
//   K   = (default, stable) solve K*phi = rhs with assembled stiffness from
//         assembleFull. Produces a stable, well-behaved cavity solve but
//         div_max decays slowly toward zero because K is the continuous
//         Laplacian discretization, not the discrete D D^T conjugate of
//         this code's divergence operator.
//   DDT = Matrix-free Galerkin Laplacian A = D M^{-1} D^T. The corrector's
//         grad operator uses M^{-1} D^T to make the projection algebraically
//         exact: div(u^{n+1}) = roundoff every step. ~3-4x slower per CG iter
//         vs K-path; iteration count similar on uniform meshes (~50-200 on
//         cube16). Production preconditioning (multigrid or Hypre on assembled
//         D D^T) is a separate work item.
enum class PressureSolveKind { K, DDT };

template<typename KeyType, typename RealType, typename ElementTag = HexTag> struct NSStepper;

template<typename KeyType, typename RealType, typename ElementTag>
void validate_outlet_continuity(NSStepper<KeyType, RealType, ElementTag>& s);

// Every local hex (owned and halo: the kernels read both) has a map with a finite, positive Jacobian
// determinant at its centre and at the 2x2x2 Gauss points, and finite, positive sub-control volumes.
// The convection/SUPG kernel and the lumped mass would otherwise leave such a hex out silently.
// Collective, at setup: throws std::invalid_argument on every rank.
template<typename KeyType, typename RealType, typename ElementTag>
void validateHexGeometry(NSStepper<KeyType, RealType, ElementTag>& s)
{
    if constexpr (std::is_same_v<ElementTag, HexTag>)
    {
        const size_t elements = s.domain.getElementCount();
        const size_t n        = s.domain.getNodeX().size();
        int bad               = 0;
        if (elements > 0)
        {
            const auto cp = connPtrs<ElementTag, KeyType>(s.domain.getElementToNodeConnectivity());
            const KeyType *c0 = cp[0], *c1 = cp[1], *c2 = cp[2], *c3 = cp[3];
            const KeyType *c4 = cp[4], *c5 = cp[5], *c6 = cp[6], *c7 = cp[7];
            const RealType *x = s.domain.getNodeX().data(), *y = s.domain.getNodeY().data();
            const RealType* z = s.domain.getNodeZ().data();
            bad = mars::transformReduce(
                thrust::counting_iterator<size_t>(0), thrust::counting_iterator<size_t>(elements),
                [=] __device__(size_t e) -> int {
                    const KeyType* cc[8] = {c0, c1, c2, c3, c4, c5, c6, c7};
                    RealType coords[8][3];
                    for (int i = 0; i < 8; ++i)
                    {
                        const size_t node = size_t(cc[i][e]);
                        if (node >= n) return 1;
                        coords[i][0] = x[node];
                        coords[i][1] = y[node];
                        coords[i][2] = z[node];
                    }
                    RealType N[8], dNdx[8][3];
                    const RealType centre[3] = {0, 0, 0};
                    RealType det             = fem::hexBasisGradients<RealType>(coords, centre, N, dNdx);
                    if (!isfinite(det) || !(det > RealType(0))) return 1;
                    const RealType gp = RealType(0.57735026918962576451);
                    for (int q = 0; q < 8; ++q)
                    {
                        const RealType xi[3] = {(q & 1) ? gp : -gp, (q & 2) ? gp : -gp, (q & 4) ? gp : -gp};
                        det                  = fem::hexBasisGradients<RealType>(coords, xi, N, dNdx);
                        if (!isfinite(det) || !(det > RealType(0))) return 1;
                    }
                    for (int c = 0; c < 8; ++c)
                    {
                        const RealType v = hexSubVolume(coords, c);
                        if (!isfinite(v) || !(v > RealType(0))) return 1;
                    }
                    return 0;
                },
                0, thrust::maximum<int>());
        }
        int global = 0;
        MPI_Allreduce(&bad, &global, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
        if (global)
            throw std::invalid_argument("hex mesh: an element has a nonpositive or nonfinite Jacobian determinant "
                                        "or sub-control volume (inverted or degenerate)");
    }
}

template<typename KeyType, typename RealType, typename ElementTag>
void assemble_outlet_continuity(NSStepper<KeyType, RealType, ElementTag>& s,
                              const RealType* u, const RealType* v, const RealType* w,
                              cstone::DeviceVector<RealType>& residual);

// Forward declaration so the setup-time MARS_DDT_PROBE_DIFF diagnostic can
// call applyDDTPerNode (defined later in this file).
template<typename KeyType, typename RealType, typename ElementTag = HexTag>
void applyDDTPerNode(NSStepper<KeyType, RealType, ElementTag>& s,
                     cstone::DeviceVector<RealType>& phi,
                     cstone::DeviceVector<RealType>& outAcc,
                     cstone::DeviceVector<RealType>& gxAcc,
                     cstone::DeviceVector<RealType>& gyAcc,
                     cstone::DeviceVector<RealType>& gzAcc);

// The two fields the Rhie-Chow face flux needs beyond u and p, neither of which the stepper leaves
// in a usable state after a step: the projected nodal gradient is written on OWNED dofs only, and
// the per-node D is a step-local temp. Both must be halo-complete because a face value averages its
// two endpoints. Built once per report so the three cut planes share it instead of each redoing
// four halo exchanges.
template<typename RealType>
struct VmsFluxCtx
{
    cstone::DeviceVector<RealType> Gx, Gy, Gz, tauNode;
    RealType tauScalar = 0;
    // Timestep and BDF state belong to the frozen context too: assembly, the acceptance residual
    // and every diagnostic must agree on which dtEff produced these coefficients. BDF2 makes the
    // momentum diagonal 3M/(2dt), so reading the wrong one puts the coefficient 1.5x off.
    RealType dtEff     = 0;
    bool     bdf2      = false;
    bool     keepSmooth = true;
    bool     valid     = false;
};

template<typename KeyType, typename RealType, typename ElementTag>
struct NSStepper
{
    using DomainT = ElementDomain<ElementTag, RealType, KeyType, cstone::execution::Gpu>;

    DomainT& domain;
    SolverKind solverKind;
    int blockSize;
    int maxIter;
    RealType tolerance;
    int rank;
    int numRanks;
    PressureSolveKind pressureSolve = PressureSolveKind::K;
    // Path A (div^T gradient) was attempted but is unstable: the CVFEM stiffness
    // matrix K assembled by assembleFull discretizes the continuous Laplacian,
    // not D D^T from this scatter pattern. So phi solved against K is not the
    // phi that D^T would cancel divergence with -> projection diverges.
    // Default is the SCS gradient (legacy); the div^T path stays available
    // under --experimental-divT for future Path B (Rhie-Chow) work.
    bool useLegacyGradient = true;

    size_t nodeCount    = 0;
    size_t elementCount = 0;
    int numOwnedDofs    = 0;
    int numTotalDofs    = 0;
    int nnz             = 0;

    // DOF mapping + lumped mass + BC mask (per-OWNED-DOF for the mask).
    cstone::DeviceVector<int>     d_node_to_dof;
    cstone::DeviceVector<RealType> d_mass;       // per OWNED DOF
    cstone::DeviceVector<RealType> d_massNode;   // per NODE (owned + ghosts halo-exchanged); read by DDT assembler
    cstone::DeviceVector<uint8_t>  d_isBdryDof;
    // Path-B mask for multi-rank periodic: marks owned slave DOFs whose master
    // lives on a remote rank. enforceBcMatrixKernel zeros those rows and sets
    // diag=1 (Dirichlet identity); the runImplicit RHS-zero step + post-solve
    // crossRankPeriodicBroadcastDof restore x[slave]:=x[master]. Empty on
    // single-rank or non-periodic runs.
    cstone::DeviceVector<uint8_t>  d_isPeriodicXRSlaveDof;
    cstone::DeviceVector<uint8_t>  d_isPeriodicXRSlaveNode;  // per-NODE Path-B mask, halo-exchanged so symmetric column-zero hits ghost copies too
    // Pressure BC: in cavity mode, use a single corner pin (pressurePinDof).
    // In channel mode, use a Dirichlet mask (d_isPressureBdryDof) over the
    // entire outflow face. Exactly one mechanism is active per run.
    int pressurePinDof = -1;   // owned-DOF id on the owning rank; -1 elsewhere (or in channel mode)
    int pressurePinRank = 0;   // global rank that owns the pin
    // Native (pre-BC) assembled-DDT diagonal at the pump single-pin row. Captured
    // before BC enforcement so the AMG-friendly diagonal can be restored after the
    // whole-face kernel forces the pin diagonal to 1.0. 0 => not captured / not used.
    RealType pinNativeDiagDDT = RealType(0);
    cstone::DeviceVector<uint8_t> d_isPressureBdryDof;   // size numOwnedDofs; only used in channel mode
    // FIX B (pump --pump-dp>0): per-OWNED-DOF target pressure at the masked
    // faces (pumpDp on inlet, 0 on outlet, 0 elsewhere). The lift enforce reads
    // it as rhs=target-p^n so the solved pressure clamps to the head. Empty for
    // pumpDp<=0 (cavity/channel/TGV never touch this).
    cstone::DeviceVector<RealType> d_pPhiTargetDof;
    // Face flux: the outlets' prescribed pressure the stored p was last solved with (p_bar^n, per owned
    // DOF) and this step's change, p_bar^{n+1} - p_bar^n. The predictor closes its gradient with p_bar^n,
    // the corrector with the change (faceFluxCloseGradient), so a time-varying target enters through the
    // projection in the step it changes, the incremental scheme's open boundary condition. Closing the
    // predictor with p_bar^{n+1} and the increment with 0 lagged the outlets' pressure by about half a
    // step: Womersley flow (benchmarks/womersley) first order in time, its lag 1.4 deg off at N 32.
    cstone::DeviceVector<RealType> d_faceFluxTargetPrev;
    cstone::DeviceVector<RealType> d_faceFluxTargetDelta;
    // Full-strength (unramped) copy of d_pPhiTargetDof. rescalePumpDpTarget
    // writes d_pPhiTargetDof = ramp * base each step so --source-ramp-steps can
    // bring the pressure head 0->full gently (an impulsive full head from rest
    // shocks the explicit advection -> blowup). Empty when no ramp / no pumpDp.
    cstone::DeviceVector<RealType> d_pPhiTargetDofBase;
    // FIX-B open-face node mask (size nodeCount): 1 at inlet/outlet nodes whose
    // velocity is FREE (pumpDp>0 pressure-driven openings). The advection kernel
    // clamps the upwind value drawn from these nodes to 0 (exterior reference),
    // supplying the momentum boundary closure the interior-only SCS scatter
    // lacks. Empty unless pumpDp>0 -> no clamp, byte-identical.
    cstone::DeviceVector<uint8_t> d_isOpenFaceNode;
    // Per-NODE pressure-Dirichlet mask (size nodeCount, halo-exchanged so
    // ghost slots see the owner's flag). Includes the single corner pin
    // (cavity) AND every outflow-face DOF (channel/pump). Used by symmetric
    // column-zeroing on the assembled DDT CSR so non-owning ranks also zero
    // out their ghost-copy columns; without this, the cavity pin was only
    // enforced symmetrically on rank 0 and the channel mask only on each
    // owner, leaving the global matrix asymmetric and AMG misbehaving.
    cstone::DeviceVector<uint8_t> d_isPressureBdryNode;
    // Per-NODE velocity-Dirichlet mask (size nodeCount, halo-exchanged so ghost
    // slots see the owner's flag). Mirrors d_isPressureBdryNode but driven by
    // the velocity BC predicate (d_isBdryDof). Used by symmetric column-zero
    // on d_valuesVel for Channel/Pump -- without it the velocity matrix is
    // row-cleared but not column-cleared, breaking SPD with many ~125k
    // Dirichlet DOFs + 5-OOM diag spread on anisotropic BL cells flips pAp
    // sign and breaks cstone CG (cg_iter_uvw=FAIL on any non-trivial RHS).
    cstone::DeviceVector<uint8_t> d_isBdryNode;
    // Inverse of nodeToDof: dofToNode[dof] = local-node-index. Size numTotalDofs
    // (= nodeCount). Used by symmetric col-zero kernel to map a column local
    // DOF back to its local node, so the per-NODE mask can be consulted.
    cstone::DeviceVector<int> d_dofToNode;

    // Per-node velocity targets for the cavity BC. Boundary nodes hold the
    // prescribed value (u=1 on top, 0 elsewhere); interior nodes hold 0 (unused).
    cstone::DeviceVector<RealType> d_uTarget, d_vTarget, d_wTarget;
    // Unramped snapshot of the inlet velocity target (built at full uinfBase), used by
    // rescaleInletVelocityTarget so the per-step ramp scales from the base, not cumulatively.
    cstone::DeviceVector<RealType> d_uTargetBase, d_vTargetBase, d_wTargetBase;

    // Geometry: SCS area vectors per (element, face). Same source used by the
    // implicit assembler, the advection scatter, the gradient, the divergence.
    cstone::DeviceVector<RealType> d_areaVec_x;
    cstone::DeviceVector<RealType> d_areaVec_y;
    cstone::DeviceVector<RealType> d_areaVec_z;

    // Two CSR matrices: velocity (M/dt + nu K) with Dirichlet velocity BC;
    // pressure (K) with pure Neumann + a single-DOF pin. Share rowPtr/colInd/
    // diagPtr (full 27-NNZ Laplacian sparsity required by assembleFull);
    // values are stored separately.
    cstone::DeviceVector<int> d_rowPtr;
    cstone::DeviceVector<int> d_colInd;
    cstone::DeviceVector<int> d_diagPtr;
    cstone::DeviceVector<RealType> d_valuesVel;
    cstone::DeviceVector<RealType> d_valuesPre;
    // Restore bare K before each outlet-operator refresh; derivatives must never accumulate.
    cstone::DeviceVector<RealType> d_outlet_pressure_base;
    // Penalised projection (setPenalisedProjection): the Brinkman penalty's W per local node and
    // the nodal coefficient beta = c V / (c V + W / eta), c = 1 / dtEff, that it gives the
    // pressure operator and the corrector. Empty and off unless a caller sets it.
    cstone::DeviceVector<RealType> d_penaltyW;
    cstone::DeviceVector<RealType> d_penaltyBeta;
    RealType                       penaltyInvEta     = RealType(0);
    RealType                       penaltyBetaDtEff  = RealType(0);
    CvfemKernelVariant             laplacianVariant  = CvfemKernelVariant::Tensor; // setup's, for refreshes
    bool                           penalisedProjection = false;
    bool                           penaltyBetaDirty    = false;
    // CSR assembly visits every outlet facet touching an owned row, including halo tets.
    // The separate opening list remains uniquely owned for continuity's reverse-add.
    cstone::DeviceVector<int> d_pressure_tri_node, d_pressure_tri_element, d_pressure_tri_opposite;
    cstone::DeviceVector<RealType> d_pressure_tri_area_x, d_pressure_tri_area_y, d_pressure_tri_area_z;
    cstone::DeviceVector<int> d_outlet_invalid_anchor;
    cstone::DeviceVector<RealType> d_valuesPreScaled;  // K scaled by A_fem's D^-1/2 (precond only)
    // Assembled D M^-1 D^T uses its OWN reduced (7-NNZ) sparsity that exactly
    // matches the SCS-face graph the assembler writes to. Sharing K's 27-NNZ
    // sparsity left ~20 explicit-zero entries per row that confused Hypre
    // BoomerAMG's coarsening (the stored zeros made the graph denser than the
    // operator). Separate CSR avoids that. Diagnosed via parallel research
    // agents during Phase E Stage 4 debug.
    cstone::DeviceVector<int> d_rowPtrDDT;
    cstone::DeviceVector<int> d_colIndDDT;
    cstone::DeviceVector<int> d_diagPtrDDT;
    int nnzDDT = 0;
    cstone::DeviceVector<RealType> d_valuesDDT;
    // Assembled EXACT conjugate operator A_fem = D_fem M^-1 D_fem^T for the
    // --pressure-k FEM projection. Replaces the Galerkin K (Apre) on that path:
    // the corrector applies M^-1 D_fem^T, so D_fem u^{n+1}=0 requires the solved
    // operator to be D_fem M^-1 D_fem^T exactly (K is not equal to it). Reuses the
    // DDT two-hop tet sparsity (a correct superset of the FEM Gram pattern); only
    // built when useFemProjection. Pinned identically to Apre/AddT.
    cstone::DeviceVector<int> d_rowPtrFemGram;
    cstone::DeviceVector<int> d_colIndFemGram;
    cstone::DeviceVector<int> d_diagPtrFemGram;
    int nnzFemGram = 0;
    cstone::DeviceVector<RealType> d_valuesFemGram;
    RealType pinNativeDiagFemGram = RealType(0);
    // Symmetric-Jacobi scaling of A_fem so BoomerAMG can solve it on the big,
    // non-uniform pump mesh. A_fem = D_gal M_lumped^-1 D_gal^T inherits a
    // near-zero eigenvalue from the lumped-mass diagonal spread (variable cell
    // volumes), so the raw operator is near-singular (minDiag/sum|offdiag|~0.02)
    // and Hypre returns a non-physical |x|~1e6. We solve the scaled system
    // A_hat = D^-1/2 A_fem D^-1/2 (unit diagonal) and recover x = D^-1/2 y.
    // d_femGramInvSqrtDiag holds D^-1/2 per OWNED DOF (size numOwnedDofs), built
    // once at setup after the pin block (before wrapIntoSparseMatrix). The same
    // values scale the RHS (b_hat=D^-1/2 b) and un-scale the solution every
    // pressure solve. Empty when MARS_FEMGRAM_NOSCALE=1 (A/B fallback to raw A_fem).
    cstone::DeviceVector<RealType> d_femGramInvSqrtDiag;
    // Cached diagonal of the BC-modified DDT operator (size numOwnedDofs),
    // used as the Jacobi preconditioner by solvePressureDDT. Extracted once
    // at setup after BC enforcement + optional shift.
    cstone::DeviceVector<RealType> d_diagDDT;
    // Per-NODE operator-diagonal floor for the matrix-free DDT. A sliver cell (tiny
    // SCS face areas) gives a tiny true operator diagonal -> phi spikes there -> the
    // projection blows up. shift_i = max(0, epsFloor - diag_i) raises ONLY those
    // degenerate rows to epsFloor (0 on the healthy bulk -> byte-identical there).
    // Added inside applyDDTPerNode as out[i] += shift_i*phi[i] (a positive diagonal
    // add -> keeps the operator SPD). Distinct from the Jacobi clip (preconditioner only).
    // Floor for the clipped Jacobi preconditioner: z = r / max(diag, eps).
    // Default is 1e-3 * max(diag), computed at the setup-time cache build.
    // Env MARS_DDT_JACOBI_CLIP_FRAC overrides the 1e-3 fraction.
    RealType diagDDTEpsClip = RealType(0);

    // Owned-row SparseMatrix wrappers consumed by CG/Hypre.
    using Matrix = SparseMatrix<int, RealType, cstone::execution::Gpu>;
    Matrix Avel;
    Matrix Apre;
    Matrix AddT;
    Matrix AFemGram;
    // Symmetric-Jacobi-scaled copy of K (Apre), scaled by the SAME D^-1/2 that
    // scales A_fem. Used ONLY as the AMG preconditioner for the scaled-A_fem
    // Gram solve: scaling A_fem fixes its near-singular lumped-mass eigenvalue,
    // and K must be scaled by the identical factors to stay a consistent
    // preconditioner. Shares Apre's sparsity (d_rowPtr/d_colInd).
    Matrix ApreScaled;

    // Per-node solution fields. Sized nodeCount; ghost slots refreshed by
    // exchangeNodeHalo after each update.
    cstone::DeviceVector<RealType> d_u, d_v, d_w;            // velocity
    cstone::DeviceVector<RealType> d_uStar, d_vStar, d_wStar;        // after predictor
    cstone::DeviceVector<RealType> d_uStarStar, d_vStarStar, d_wStarStar;  // after diffusion
    cstone::DeviceVector<RealType> d_p;                       // pressure (n)
    cstone::DeviceVector<RealType> d_phi;                     // pressure correction
    // Stash of normalized div(u**) per node, captured during the pressure
    // solve, reused by the rotational pressure correction: p = p + phi - nu*div(u**).
    // Sized lazily in runPressureSolveStep.
    cstone::DeviceVector<RealType> d_divUStar;
    bool rotationalPressureCorrection = false;
    RealType nuCached = 0;  // remember nu so runCorrectorStep can apply -nu*div(u*)
    // Advection form selector. The flux kernel branches on advScheme:
    //   Skew   = Verstappen central skew-symmetric (discrete KE conservation;
    //            needed for periodic NS where no wall dissipation exists).
    //   Upwind = 1st-order upwind (stable at any Re; cavity/channel default).
    //   BarthJespersen = 2nd-order upwind with a node gradient reconstruction
    //            limited by Barth-Jespersen, matching the mesh developers'
    //            legacy advection. Tet-only path built in this file.
    enum class AdvScheme { Skew, Upwind, BarthJespersen };
    AdvScheme advScheme = AdvScheme::Skew;
    cstone::DeviceVector<RealType> d_gradPx, d_gradPy, d_gradPz;
    cstone::DeviceVector<RealType> d_gradPhix, d_gradPhiy, d_gradPhiz;

    // Barth-Jespersen state (allocated lazily in runPredictorStep only when
    // advScheme==BarthJespersen; non-BJ runs never touch these). Per-component
    // node velocity gradients grad(u), grad(v), grad(w), each (1/V_i) sum_f
    // q_face*A_f, then halo-exchanged. Limiter phi and neighbor min/max are
    // recomputed per component into the scratch buffers below.
    cstone::DeviceVector<RealType> d_gradUx, d_gradUy, d_gradUz;
    cstone::DeviceVector<RealType> d_gradVx, d_gradVy, d_gradVz;
    cstone::DeviceVector<RealType> d_gradWx, d_gradWy, d_gradWz;
    // Per-component scratch reused across the 3 momentum components: neighbor
    // min/max over edge-connected nodes (seed = node's own value) and the
    // Barth-Jespersen limiter phi in [0,1]. Sized nodeCount, halo-exchanged.
    cstone::DeviceVector<RealType> d_bjQmin, d_bjQmax, d_bjPhi;

    // BDF2 / EXT2 (Karniadakis-Israeli-Orszag 1991) history.
    // ----------------------------------------------------------
    // Standard Chorin is first-order in time + forward-Euler explicit on
    // advection. For periodic NS this is unstable: every "fix" we tried
    // (Bochev-Dohrmann, Rhie-Chow, broadcasts, skew-symmetric stencil)
    // converges to the same ~step 100 blowup. The fundamental limit is
    // the time integrator. BDF2/EXT2 is what NekRS, MFEM-Navier, and
    // deal.II step-35 all use.
    //
    // Formula (per-component scalar, kinematic pressure):
    //   predictor (step n+1, n>=1):
    //     u* = (4/3) u^n  -  (1/3) u^(n-1)
    //          - (2 dt / 3) * [ N_ext + grad(p^n)/rho ]
    //     N_ext = 2 N(u^n) - N(u^(n-1))    // EXT2 extrapolation
    //   diffusion:  (3 M / (2 dt) + nu K) u** = (3 M / (2 dt)) u*
    //   pressure:   K phi = (3 rho / (2 dt)) div(u**)
    //   corrector:  u^(n+1) = u** - (2 dt / (3 rho)) grad(phi)
    //               p^(n+1) = p^n + phi    (incremental Chorin)
    //
    // Step 0 (bootstrap): no u^(n-1) yet -> fall back to BDF1 (the
    // existing Chorin formulas). At step 1, switch to BDF2 with the
    // u^0 stored as u^(n-1).
    bool useBdf2 = true;
    int  bdfStep = 0;     // 0 = use BDF1 (no history yet); >=1 = use BDF2
    // Velocity history (u at step n-1). Sized lazily by setupNSStepper.
    cstone::DeviceVector<RealType> d_u_nm1, d_v_nm1, d_w_nm1;
    // Advection accumulator history: N(u^n) and N(u^(n-1)) per node.
    // Promoted from step-local scratch to persistent so EXT2 can reuse.
    // Sized lazily by setupNSStepper.
    cstone::DeviceVector<RealType> d_advU_n,   d_advV_n,   d_advW_n;
    cstone::DeviceVector<RealType> d_advU_nm1, d_advV_nm1, d_advW_nm1;
    // Second velocity matrix for BDF2 (coefficient 3M/(2dt) + nu K).
    // Built once at setup alongside the BDF1 matrix; used from step 1 on.
    cstone::DeviceVector<RealType> d_valuesVel_bdf2;
    Matrix Avel_bdf2;
    // Free-slip walls (setupSlipWalls): per axis, whether any rank has slip nodes; the owned DOFs and the
    // local nodes (halo-complete) whose component a is 0; and the velocity matrix with one axis's slip
    // rows and columns made identity, refilled before that component's solve.
    bool slipActive[3] = {false, false, false};
    cstone::DeviceVector<uint8_t> d_isSlipDof[3];
    cstone::DeviceVector<uint8_t> d_isSlipNode[3];
    Matrix AvelSlip;

    // dt the velocity-diffusion mass diagonals (M/dt and 3M/(2dt)) were baked
    // with. With adaptive CFL dt changes per step but the matrix is assembled
    // once at setup -> the diagonal must be patched when dt changes, else the
    // diffusion solve multiplies velocity by dt_matrix/dt_current instead of
    // damping it (a runaway). runImplicitDiffusionStep re-adds the delta.
    RealType matrixDt = RealType(0);

    // --implicit-advection: freeze the convecting velocity at u^n, assemble
    // C(u^n) into the velocity matrix and drop the explicit advection from the
    // predictor. The step is then limited by accuracy, not CFL. OFF -> every
    // line below is skipped and the run is byte-identical to the explicit path.
    bool implicitAdvection = false;
    // SUPG streamline stabilization on C(u^n). --supg. OFF leaves the plain
    // Galerkin convection operator byte-identical.
    bool useSupg = false;
    // Picard / deferred-correction outer loop (--picard=N). The advection is
    // re-evaluated at the current iterate each sweep, so at convergence the BJ
    // flux is evaluated at u^(n+1) -- implicit BJ, without BJ ever entering a
    // matrix. nPicard=1 is the plain single-pass path, byte-identical.
    int      nPicard          = 1;
    RealType picardTol        = RealType(1e-3);
    bool     picardAdvAtIterate = false;   // set by the loop, not by the user
    int      lastPicardSweeps = 0;
    RealType lastPicardRes    = 0;
    cstone::DeviceVector<RealType> d_picardPrevU, d_picardPrevV, d_picardPrevW;
    // Conservative -> advective correction on the EXPLICIT upwind/BJ advection.
    // --div-correct. Skew already carries half of it, so it is gated off there.
    bool useDivCorrect = false;
    // Per-node face mass-flux divergence sum(mdot); scratch for --div-correct.
    cstone::DeviceVector<RealType> d_divU;
    // Pristine velocity-matrix values (mass coefficient + nu*K + BC rows),
    // snapshotted from Avel/Avel_bdf2 right after the SparseMatrix wrap. C(u^n)
    // changes every step, so the base has to be restored before each re-scatter
    // or the convection would accumulate. Only allocated when the flag is on.
    cstone::DeviceVector<RealType> d_velBase, d_velBaseBdf2;
    // dt the snapshot above was baked with. Kept separate from matrixDt because
    // the restore undoes any in-place dt patching done since.
    RealType velBaseDt = RealType(0);

    // Per-step diagnostics
    // With PISO inner corrections (nCorrectors>1) this is the LAST inner
    // pass's count, not the sum -- each pass's solve overwrites it.
    int lastPressureIters = 0;
    RealType lastPressR0    = 0;  // initial absolute residual |r0| of the pressure CG this step
    RealType lastPressResid = 0;  // final relative residual |r|/|r0| at the pressure CG's exit
    int lastUIters = 0, lastVIters = 0, lastWIters = 0;
    RealType lastDivMax     = 0;  // |div(u^{n+1})| max -- post-corrector, PLAIN nodal operator
    RealType lastDivRms     = 0;  // |div(u^{n+1})| RMS over interior owned DOFs; less ring-sensitive
    RealType lastDivMaxPre  = 0;  // |div(u**)|    max -- pre-corrector (= b magnitude / V scaled)
    // The ONE frozen VMS/RC context for the current step. Built once by the pressure assembly;
    // diagnostics and the acceptance residual must READ it, never rebuild. A rebuild after the
    // corrector sees a different p and therefore reports a state the solve never used.
    VmsFluxCtx<RealType> vmsCtx;

    RealType lastDivRC      = 0;  // |div_RC(u^{n+1})| max -- the operator RC actually zeros (only set when useRhieChow)
    RealType lastDivRCRms   = 0;  // same field's RMS; max is dominated by the ring next to the outlet
    RealType lastGradPRms   = 0;  // RMS of grad(p^n) magnitude  -- predictor input
    RealType lastGradPhiRms = 0;  // RMS of grad(phi)  magnitude -- corrector input

    // Hypre-specific persistent state (only filled when solverKind == Hypre).
    int64_t globalRowStart = 0;
    int64_t globalRowEnd = 0;
    int64_t numInteriorGlobal = 0;
#ifdef MARS_ENABLE_HYPRE
    thrust::device_vector<HYPRE_BigInt> d_localToGlobalDof;
#endif

    // Cached bbox for BC marking (constant on a fixed mesh).
    RealType xmin = 0, xmax = 1, ymin = 0, ymax = 1, zmin = 0, zmax = 1;
    RealType bboxEps = 0;
    RealType lidU = 1;

    // BC configuration. Cavity: Dirichlet u=lidU on top face, u=0 on others.
    // Channel: Dirichlet u=Uinf on x=xmin inflow, u=v=w=0 on y/z walls,
    // natural (Neumann) on x=xmax outflow.
    // Pump: per-side-set Dirichlet driven by Exodus side-sets. walls=no-slip
    //   (u=v=w=0), in=Uinf, out=Dirichlet p=0, other named side-sets get
    //   full Dirichlet u=Uinf (extra Dirichlet walls; true slip BCs are
    //   a follow-up). Side-set local-node lists must be populated before
    //   setupNSStepper(). NSStepper does not allocate or free them.
    // Periodic: triply periodic box. No Dirichlet on velocity. Pressure
    // null-space removed by global-mean subtraction every step. Requires
    // periodicMap to be set before setupNSStepper().
    enum class BCKind { Cavity, Channel, Pump, Periodic };
    BCKind bcKind = BCKind::Cavity;
    RealType Uinf = 1;   // channel/pump inflow speed; reuses lidU value via CLI
    RealType uinfBase = 1;   // unramped full-strength inflow speed (for --source-ramp-steps)
    // Pump interior IC. Default: start from REST (0,0,0) and let the inlet drive
    // the flow along the geometry. The old uniform (Uinf,0,0) everywhere seeds a
    // spurious +x flow in BOTH tanks regardless of the real inlet orientation,
    // which fights the true inlet->passage->outlet pattern. Set false to restore
    // the legacy free-stream IC (--pump-uniform-ic).
    bool pumpZeroIC = true;
    // Inlet velocity direction (unit vector). Default +x for legacy channel/pump.
    // The pump driver sets this to the INWARD normal of the inlet side-set so
    // the prescribed Uinf is applied normal to the opening, not along a global
    // axis. Inlet velocity = Uinf * (inletDirX, inletDirY, inletDirZ).
    RealType inletDirX = 1, inletDirY = 0, inletDirZ = 0;
    // Optional PER-NODE inlet inward normals, aligned 1:1 with inletNodes. When
    // non-empty the pump BC drives each inlet node along ITS OWN local surface
    // normal (Uinf * dir[k]) instead of the single global inletDir above -- the
    // velocity stays normal to a curved inlet. Empty -> fall back to inletDir.
    std::vector<RealType> inletDirXPerNode, inletDirYPerNode, inletDirZPerNode;
    // Mass-conserving outlet (pump). When outletU > 0, the Pump outlet nodes are
    // tagged as a velocity-Dirichlet OUTFLOW with velocity outletU along the
    // OUTWARD normal (outletDir), sized so the outlet flux removes the inlet
    // flux -> balances net through-flux so the projection is well-posed (a
    // velocity-inlet + pressure-only outlet leaves an unprojectable mode). The
    // outlet still gets p=0 for the pressure null-space. outletU<=0 keeps the
    // legacy natural-Neumann outflow.
    RealType outletU = -1;
    RealType outletDirX = 1, outletDirY = 0, outletDirZ = 0;
    bool outletDoNothing = true;  // do-nothing outlet (free velocity + p=0 face); false = mass-conserving velocity outlet

    // FIX B -- pressure-drop drive. The CVFEM divergence operator integrates only
    // interior SCS faces, so a velocity prescribed on the inlet opening is invisible
    // to the pressure solve (the exterior opening face is in no scsLR pair) and the
    // corrector freezes velocity-Dirichlet nodes -> no through-flow. Instead, drive
    // the pump with a pressure DROP: p=pumpDp on the inlet face, p=0 on the outlet
    // face, velocities FREE at both. The flux then EMERGES from the interior pressure
    // gradient, which IS SCS-captured -> visible -> through-flow. Two pressure-Dirichlet
    // faces remove the null space (nonsingular A, no pin needed), so startup is safe.
    // pumpDp<=0 disables FIX B entirely: the pump behaves exactly as the legacy
    // mass-conserving (or do-nothing) velocity outlet. Driver sets it from --pump-dp=.
    RealType pumpDp = 0;

    // Physical pressure targets on the masked outlet DOFs: phi = target - p_old,
    // including a target of zero. Fill d_pPhiTargetDof for every owned DOF before runNsStep.
    // Supported with Pump/do-nothing outlets, one DDT/Hypre corrector using assembled K
    // and GMRES. Unsupported modes and malformed targets are rejected before the step.
    // All ranks must enable this flag together; keep the setup and boundary masks fixed.
    bool outletPressureLift = false;

    // Flux-consistent Neumann openings (--flux-neumann). The openings keep their
    // ASSEMBLED pressure rows instead of being masked Dirichlet, and the target flux
    // enters the pressure RHS as S_i = sum_j (A_f/12)(1+delta_ij) Un_j -- which the
    // driver already builds as d_femFluxWin/Wout. The opening VELOCITIES are then left
    // free: locking them is what makes the flux source inconsistent (the projection is
    // asked to satisfy a constraint at nodes the corrector may not touch), and is why
    // --opening-flux-source alone blows up. Needs one INTERIOR null-space pin: a pin
    // sitting on an opening corrupts that face's row. Derivation + 1-element and
    // multi-element replicas (O(h) convergent): internal-notes/plan_flux_neumann_inlet.md
    // sections 8-11, scripts/flux_neumann_replica{,_multi}.py.
    bool fluxNeumann = false;
    int  pressurePinInteriorDof = -1;   // chosen off the openings when fluxNeumann
    // Ramp-start fraction for the seeded head (driver sets = 1/sourceRampSteps
    // when ramping, else 1). Avoids a full-head grad(p^n) kick on step 0.
    RealType pumpDpSeedScale = 1;
    // FIX-B #3: project open-face velocity onto its face normal (zero tangential)
    // each step -- removes the free tangential DOF that feeds the dP>=1e4 runaway
    // (pressureInletOutletVelocity). pumpDp>0 + --open-normal-proj only.
    bool useOpenFaceNormalProj = false;
    // FIX-B #2: dynamic-head inlet target p=p0-0.5*rho*u_in^2 (totalPressure) --
    // negative feedback so the flow settles instead of running away at high head.
    // pumpDp>0 + --total-pressure only.
    bool useTotalPressureHead = false;
    // FIX-B #1: route the RAW (un-rescaled) consistent opening flux onto the
    // divergence RHS as the boundary mass-balance term the Dirichlet face omits
    // (fixedFluxPressure). The femConsistent net-zero oScale is SKIPPED here --
    // with two Dirichlet faces the through-flow is free, so forcing net-zero would
    // re-impose the mass constraint the head sets. pumpDp>0 + --flux-pressure-bc.
    bool useFluxPressureBc = false;

    // Per-node OUTWARD outlet area-vectors (un-normalized, nodeCount-sized, zero
    // off the outlet). Used only by the through-flow diagnostic to measure
    // Q_out = sum_owned( u . outletAreaVec ). Filled by the driver.
    cstone::DeviceVector<RealType> d_outletAreaVecX, d_outletAreaVecY, d_outletAreaVecZ;

    // Average-pressure outlet trace, OpenAccel's averageStaticPressure (flowModel.cpp:21037):
    //     p_trace = p_ref + (1-beta)*(p_sample - mean_A(p_sample))
    // It prescribes the area-weighted MEAN and KEEPS the spatial fluctuation: at beta=0.05, 95% of
    // the variation survives. It is not a temporal relaxation and not 5% forcing.
    //
    // Held in its OWN field and never written back into d_p. That is the whole point: the pressure
    // unknowns must stay free. Feeding a hard p=0 face into the map returns 0, and repeatedly
    // clamping the same unknown with it converges to a uniform face -- neither is the reference BC.
    // outletBeta < 0 disables it and keeps the classic p=0 Dirichlet outlet.
    RealType                       outletBeta = RealType(-1);
    SolverProfile                  outlet_profile;
    int                            outlet_preconditioner = -1; // collective selection: legacy, reuse, AMG cycle
    RealType                       outletPRef = RealType(0);
    int                            outlet_max_corrections = 100;
    RealType                       outlet_relative_tolerance = RealType(1e-6);
    RealType                       outlet_divergence_tolerance = RealType(1e-8); // 1/s
    RealType                       outlet_flux_tolerance = RealType(1e-12);     // volume/s
    RealType                       outlet_max_damping = RealType(1);
    bool                           outlet_check_jacobian = false;
    int                            last_outlet_corrections = 0;
    RealType                       last_outlet_damping = 0;
    RealType                       last_outlet_residual_rms = 0, last_outlet_residual_max = 0;
    RealType                       last_outlet_balance = 0;
    cstone::DeviceVector<RealType> d_outlet_residual, d_outlet_trial_residual;
    cstone::DeviceVector<RealType> d_outlet_base_u, d_outlet_base_v, d_outlet_base_w, d_outlet_base_p;
    cstone::DeviceVector<RealType> d_outlet_rhs, d_outlet_solution;
    cstone::DeviceVector<RealType> d_outlet_krylov, d_outlet_action;
    cstone::DeviceVector<RealType> d_outlet_delta_u, d_outlet_delta_v, d_outlet_delta_w;
    cstone::DeviceVector<double> d_outlet_krylov_products;
    cstone::DeviceVector<RealType> d_outlet_gradient_acc_x, d_outlet_gradient_acc_y, d_outlet_gradient_acc_z;
    cstone::DeviceVector<double> d_outlet_flux_in, d_outlet_flux_out, d_cut_partial;
    cstone::DeviceVector<RealType> d_pTraceOutlet;      // nodeCount; meaningful where the outlet scalar area is nonzero
    // sum_f |A_f|/3 per node -- the SCALAR area, which is NOT |sum_f A_f/3|. The two agree only
    // when a node's facet normals are aligned; on a bent or curved outlet the vector norm
    // under-weights, and where normals cancel it can read zero on a node with real area.
    // The physical area-weighted mean needs this one.
    cstone::DeviceVector<RealType> d_outletAreaScalar;
    RealType                       lastOutletTraceMean = RealType(0);
    RealType                       lastOutletArea      = RealType(0);

    // Per-node OUTWARD inlet area-vectors (un-normalized, nodeCount-sized, zero
    // off the inlet). Filled by the driver when useOpeningFluxSource is on. The
    // magnitude at a node is its share of the opening area; direction is outward.
    cstone::DeviceVector<RealType> d_inletAreaVecX, d_inletAreaVecY, d_inletAreaVecZ;

    // Consistent P1 opening-flux weights (FEM-projection path only). Per node,
    // w_i = sum over opening triangles f=(i,j,k) of (1/12)(2u_i+u_j+u_k).A_f,
    // with A_f the OUTWARD face area-normal and u the FULL-STRENGTH velocity the
    // BC actually imposes at each corner. This is the exact weak-form boundary
    // integral oint(N_i u.n dA) for linear u -- node-by-node, unlike the lumped
    // u_i.areaVec_i above, which agrees only in TOTAL. Under the weak-form
    // divergence the node-level lumped/consistent mismatch is a fixed spurious
    // mass source each step -> geometric hot-spot blowup. Built once by the
    // driver (owner-complete via reverse-halo fold); used INSTEAD of the lumped
    // kernel when useFemProjection is on. Inlet weights are rescaled per step by
    // the live ramp (Uinf/uinfBase); outlet weights by oScale.
    cstone::DeviceVector<RealType> d_femFluxWin, d_femFluxWout;

    // Opening (inlet+outlet) boundary facets, for the SURFACE term of the weak
    // divergence: oint N_i (u.n) dA. d_openingTriNode holds 3 local node ids per
    // facet (-1 for a corner this rank could not resolve), d_openingTriArea* the
    // facet's OUTWARD area-vector. Only the facets THIS rank owns (owner of the
    // first corner) are stored, so the per-step scatter visits each facet once.
    // Filled by the pump driver when useFemProjection is on; empty everywhere
    // else, which disables the surface term.
    cstone::DeviceVector<int>      d_openingTriNode;
    cstone::DeviceVector<RealType> d_openingTriAreaX, d_openingTriAreaY, d_openingTriAreaZ;
    // Per facet: the adjacent element and the node of it NOT on the face, plus which opening the
    // facet belongs to. OpenAccel's boundary mDot needs all three -- the pressure gradient at the
    // face comes from the adjacent tet, the projected-gradient blend pairs the face against the
    // OPPOSING node (flowModel.cpp:8354-8372), and an inlet with specified velocity carries NO
    // stabilization at all (flowModel.cpp:7181) while a pressure outlet does (:8418).
    // -1 = unresolved; such a facet falls back to the bare advective flux.
    cstone::DeviceVector<int>     d_openingTriElem;
    cstone::DeviceVector<int>     d_openingTriOpp;
    cstone::DeviceVector<uint8_t> d_openingTriIsOutlet;   // 1 = pressure outlet, 0 = velocity inlet

    // FIX 1 -- opening-flux source. The CVFEM divergence operator integrates
    // ONLY interior median-dual SCS faces (each scsLR pair links two NODES of the
    // SAME element, so sum_nodes(divAccNode)==0 identically). The exterior opening
    // face of a boundary node's dual cell -- the part lying ON the inlet/outlet
    // surface -- is in NO scsLR pair, so the prescribed opening flux never enters
    // divAccNode and the pressure solve is never told mass crosses the boundary.
    // We add the missing boundary surface integral sum( u . areaVec_opening ) to
    // divAccNode in the SAME raw volumetric-flux units as the interior scatter
    // (NOT pre-multiplied by rho/dt -- the RHS coef does that). areaVec is OUTWARD,
    // so u.areaVec is NEGATIVE at the inlet (inward jet, a source) and POSITIVE at
    // the outlet (a sink) -- the same convention as the interior scatter, where
    // positive divAccNode means net outflow. Inlet + outlet net to ~0 (mass in =
    // mass out), so the single-pin Neumann pressure system stays solvable. With
    // useFemProjection the source switches from the lumped u_i.areaVec_i to the
    // consistent P1 weights (d_femFluxWin/Wout above).
    //
    // SUPERSEDED on the FEM-projection path: the weak divergence now carries the
    // same integral inside the operator (d_openingTriNode above), computed from
    // the LIVE velocity instead of a prescribed one. Setting this flag SELECTS the
    // old external patch and switches the native term off, so the two can be run
    // against each other and can never both fire. It is still the only option
    // where the flux must be PRESCRIBED rather than measured: --flux-neumann and
    // the mass-conserving outlet, whose net-zero oScale rescale keeps the
    // single-pin Neumann RHS compatible.
    bool useOpeningFluxSource = false;

    // FIX 2 -- Dirichlet lift on the velocity diffusion. The symmetric col-zero
    // (enforceBcColMatrixKernelByNode) drops K[interior_row, boundary_col] with no
    // RHS compensation, so the inlet's prescribed velocity contributes ZERO viscous
    // momentum to its interior neighbors and the jet dies at the inlet. The lift
    // restores it: lift[row] = sum_col K[row,col]*qTarget[col] over boundary cols,
    // captured ONCE at setup (qTarget is steady for the pump) BEFORE the col-zero,
    // then subtracted from the velocity RHS every step. Walls (qTarget=0) add
    // nothing; only the nonzero inlet target lifts. Per-component (u,v,w).
    bool useDirichletLift = true;
    cstone::DeviceVector<RealType> d_velLiftU, d_velLiftV, d_velLiftW;  // owned-DOF sized

    // Constant streamwise (and orthogonal) momentum body force, added in the
    // predictor as +dt*f/rho (BDF1) and +(2dt/3)*f/rho (BDF2). Defaults to 0
    // to match Nalu-Wind / NekRS / MFEM-Navier convention (no force unless the
    // user opts in via CLI). Used for full-Dirichlet flows where a
    // uniform IC + full-Dirichlet BC has no transient otherwise; for cavity
    // the lid shears the flow and the body force stays 0. Activates per
    // component via --body-force-x|y|z=<val>.
    RealType bodyForceX = 0;
    RealType bodyForceY = 0;
    RealType bodyForceZ = 0;
    // IC velocity perturbation amplitude as a fraction of Uinf. Adds a small
    // deterministic per-node perturbation to (v, w) interior at t=0 so the
    // body force / advection has something to amplify. Without this on a
    // uniform-IC + full-Dirichlet domain, the system is a discrete
    // steady state and no flow develops -- exactly matches NekRS userdat2 /
    // Nalu-Wind ABLForcingMomentum boot pattern. Default 0 (opt-in via
    // --ic-perturb=<eps>). Standard NekRS value is ~1e-3.
    RealType icPerturbMag = 0;

    // Pump-mode side-set local-node lists. Each vector holds owned-or-ghost
    // LOCAL node indices (size_t) that the driver mapped from global Exodus
    // node IDs via cstone's d_localToGlobalNodeMap_. Populated only when
    // bcKind == Pump. Names match the Exodus mesh side-set names.
    std::vector<int> wallNodes;     // no-slip
    std::vector<int> inletNodes;    // u = Uinf
    std::vector<int> outletNodes;   // Dirichlet p = 0
    std::vector<int> extraNodes;    // top/bottom/side/sym -- u = Uinf (full Dirichlet shortcut)
    // Free-slip (symmetry) walls on axis-aligned planes: slipNodes[a], the local nodes (owned or ghost)
    // on a plane normal to axis a, whose velocity component a is 0; the other components stay free
    // (zero shear, the natural condition). A node with a full Dirichlet condition (wall, inlet, extra)
    // keeps it; a node on two such planes (an edge) has both components fixed. Pump BCs only.
    std::vector<int> slipNodes[3];

    // Optional. When bcKind == Periodic, must point to a built PeriodicMap.
    // Owned by the driver; NSStepper does not allocate or free it. The map
    // must be rebuilt by the driver after any AMR step (coords/node count
    // change) before the next runNsStep call.
    const PeriodicMap<KeyType, RealType>* periodicMap = nullptr;

    // Bochev-Dohrmann polynomial pressure projection stabilization.
    // Equal-order CG-FEM (Q1-Q1 here) does NOT satisfy the LBB / inf-sup
    // condition: the discrete pressure space admits spurious checkerboard
    // modes that the discrete gradient cannot detect. In domains with
    // Dirichlet pressure boundaries those modes are pinned by the BC; in
    // *periodic* domains they have no anchor and grow exponentially via the
    // grad(p) feedback in the predictor. Bochev & Dohrmann (2006, SISC) add
    // a consistent element-local stabilization term S = tau (q - Pi q, p - Pi p)
    // where Pi is the L2 projection onto element constants (P0 on Q1). For
    // Q1 hexes with lumped mass V_e/8 per corner, S^e_ij = tau (M^e_ij - V_e/64)
    // -- a small, symmetric element matrix added to the pressure system. This
    // controls the pressure null-space without artificially increasing the
    // velocity dissipation. tau = h^2 / (4 mu) is the canonical choice; we
    // expose it as a knob via stabPressureTau (set <= 0 to auto-pick).
    bool stabBochevDohrmann = false;
    RealType stabPressureTau = -1;
    // Rhie-Chow pressure-velocity coupling on the divergence operator.
    // The textbook CVFEM/co-located-FV stabilization (Nalu-Wind, OpenFOAM,
    // Fluent all use it). For Q1-Q1 on periodic boundaries this is the
    // correct fix for the inf-sup pathology; alternative FEM stabilizations
    // (Bochev-Dohrmann, PSPG, Codina) are FEM-canonical answers to the same
    // question but don't fit a face-flux discretization.
    bool useRhieChow      = false;
    RealType rhieChowTau  = -1;   // <=0 => auto-pick = dt/rho

    // --face-flux: the projection on a stored face flux F (mars_face_flux.hpp). The pressure
    // right-hand side is sum F* per control volume, the corrector updates F with the face form of
    // the assembled K, so sum F = 0 in every control volume with a free pressure row. The nodal
    // predictor and corrector are MARS's own. PSPG off (inert on K, and K's face form does not
    // carry it); excludes the other Rhie-Chow, VMS and FEM options.
    bool useFaceFlux          = false;
    // The Rhie-Chow bracket on p^n in F* (0: none, the default). Measured 2026-11-14 at 1 bar: at
    // weight 1 it carried 13-19 % of the delivered volume through the penalised plates in 10 ms;
    // the projection does not need it (K is compact).
    RealType faceFluxRcScale  = RealType(0);
    // Convection on the stored flux (needs --implicit-advection; validateFaceFlux refuses it without):
    // upwind F+ u_L + F- u_R with the smoothed switch |F|_eps (eps 0: the hard switch), the outlets'
    // backflow stabilisation (faceFluxBackflowBeta), and with faceFluxSecondOrder the deferred correction
    // along G u (limiter 0 none, 1 clip, 2 Venkatakrishnan with eps2 = faceFluxVenkatC h^3,
    // 3 Darwish-Moukalled). Replaces the Galerkin convection and its SUPG.
    bool faceFluxConvection   = false;
    bool faceFluxSecondOrder  = true;
    int faceFluxLimiter       = 0;
    RealType faceFluxUpwindEps = RealType(0);
    RealType faceFluxVenkatC  = RealType(0);
    // Face-flux convection at the eligible outlets: the share of the momentum entering through them that is
    // dropped (faceFluxOutletConvectionKernel). 1, the default: all (backflow stabilisation); 0: none (the
    // consistent conservative form, for openings the flow is meant to enter).
    RealType faceFluxBackflowBeta = RealType(1);
    // The same share per node (e.g. a driver's beta per opening), in place of faceFluxBackflowBeta; empty
    // (the default) on every rank: faceFluxBackflowBeta on every outlet node. Set, it holds every local
    // node, ghosts included (nodeCount), on every rank that has nodes; validateFaceFlux refuses the rest.
    cstone::DeviceVector<RealType> d_faceFluxBackflowBetaNode;
    // The pressure increment's mean, removed after the solve (af88fd3d: the opening-flux source on the
    // matrix-free DDT path, where a single pin weakly controls the constant mode; periodic boxes).
    // Removing it shifts p^{n+1} = p^n + phi by a constant each step, so where the pressure already has
    // a gauge (Dirichlet rows: prescribed opening pressures, or a pin) the stored pressure drifts off it;
    // the velocity, which sees grad(phi) only, is unchanged either way.
    //   Auto (default): on the matrix-free DDT path as before (remove); on the assembled paths (Hypre
    //                   DDT, K) only when no rank has a Dirichlet pressure row (pressureHasGauge; a pin
    //                   alone fixes an arbitrary level, so pin-only runs keep the removal).
    //   Always:         remove whenever the periodic or opening-flux condition holds (before 2026-11).
    //   Never:          remove only when the pressure has neither Dirichlet rows nor a pin.
    enum class PressureIncrementMean { Auto, Always, Never };
    PressureIncrementMean pressureIncrementMean = PressureIncrementMean::Auto;
    int pressureGauged = -1;  // pressureHasGauge's cached answer (-1: not computed yet)
    int faceFluxRcBetaPower   = 1;             // ... times (beta_L beta_R)^m on each face
    // The bracket's smooth half (faceFluxPredictKernel): 0 1/2 (g_L + g_R) . A, weighted (the default);
    // 1 without g's components that u** does not solve for (Dirichlet and slip nodes); 2 what u** carries,
    // 1/2 (beta_L g_L + beta_R g_R) . A with the same components zeroed, unweighted.
    int faceFluxRcSmoothMode  = 0;
    cstone::DeviceVector<RealType> d_faceFlux;      // [elementCount * NSCS], all local elements
    cstone::DeviceVector<RealType> d_faceFluxGradW; // G's weights per node, owner-complete
    bool faceFluxChecked      = false;
    // The pressure outlets' nodes with free velocity (owned, by node): their control volumes keep the
    // continuity row, closed by the boundary face's flux (mars_face_flux.hpp); built on first use.
    cstone::DeviceVector<uint8_t> d_faceFluxOutlet;
    long long faceFluxOutletCount = 0;                  // eligible outlet nodes over all ranks
    cstone::DeviceVector<RealType> d_faceFluxOpeningSource;  // what the pressure RHS added at the other
                                                             // opening nodes (inlet, ineligible outlets)
    bool faceFluxOutletsBuilt = false;
    bool faceFluxOperatorBuilt = false;
    RealType lastFaceFluxDivMax = 0;   // max |sum F| over control volumes with free pressure rows
    RealType lastFaceFluxDivSum = 0;   // sum of |sum F| over them

    // Nalu-Wind-style VMS pressure stabilization (NOT Rhie-Chow). Opt-in,
    // tet-only for now. Uses the residual (projected-nodal-grad - element-ip-grad),
    // no A.dx denominator -> skew-robust. tau reuses rhieChowTau (<=0 => dt/rho).
    bool useVMSStab       = false;
    // --rc-implicit: assemble the Rhie-Chow pressure sensitivity into the operator, as OpenAccel
    // does, instead of leaving the whole term on the RHS. Replaces PSPG on this path.
    bool useRcImplicit    = false;
    // --rc-only: OpenAccel's LITERAL structure. Their pressure Laplacian IS the Rhie-Chow
    // sensitivity -- there is no separate K, because in SIMPLE the velocity correction
    // u' = -D*grad(p') and the RC stabilization are the SAME term scaled by the SAME D. Our
    // projection normally splits those (K approximates D M^-1 D^T from the corrector, the RC
    // sensitivity is extra), which is why --rc-implicit can double the pressure diffusion.
    // This mode zeroes K and lets the SCS D-weighted Laplacian be the entire operator.
    bool useRcOnly        = false;
    // --rc-blend: A = (1-c)K + c*A_gram, the Rhie-Chow difference as an OPERATOR.
    bool     useRcBlend   = false;
    RealType rcBlend      = RealType(-1);   // <=0 -> (2/3)*relaxU
    RealType rhoCached    = RealType(1);   // set by the driver; the setup assembly needs it
    RealType dtCached     = RealType(1);   // ditto -- the RC sensitivity carries rho/dtEff
    // OpenAccel's relaxation, which MARS ran without entirely. Their centrifugal-pump input uses
    // 0.3 for mass, velocity and pressure alike (examples/centrifugalPump/input.i:110-114).
    // OFF by default. OpenAccel's mDotURF is only sound because SIMPLE's OUTER LOOP drives
    // m^n -> m^{n-1} within the step, so the (1-urf) terms vanish at the inner fixed point. This
    // projection has no outer loop -- the corrector runs once -- so a blend leaves (1-urf)*div(u**)
    // unprojected FOREVER, with no dt in the expression, so it does not vanish under refinement.
    RealType relaxMass    = RealType(1.0);
    RealType relaxU       = RealType(0.3);   // folds into D, as their postAssemble order does
    cstone::DeviceVector<RealType> d_mDotPrev;   // per (element, ip), for the flux blend

    // IMPLICIT PSPG pressure stabilization (the CORRECT equal-order checkerboard fix):
    // adds tau*L*phi inside applyDDTPerNode so CG solves (A+tau*L)phi=b. tau is a
    // LENGTH^2 (~h^2/24), set at setup into pspgTauAuto; pspgTau>0 overrides. Damps
    // checkerboard at ALL tau>0 (SPD, no CFL bound), unlike the explicit VMS source.
    bool usePSPG          = false;
    RealType pspgTau      = -1;   // <=0 => auto (pspgTauAuto)
    RealType pspgTauAuto  = 0;    // beta*h^2, filled at setup

    // FEM-consistent weak-form projection pair (tet-only, pairs with the K
    // pressure solve): weak divergence -integral(grad N_i . u) feeds the RHS,
    // corrector/predictor use the adjoint volume-weighted element gradient.
    // Replaces the SCS pair, whose area-vector cancellation leaves near-zero
    // modes that grow ~1.2x/step under the K projection (the pump blowup).
    // Kernels in mars_fem_projection.hpp.
    bool useFemProjection = false;

    // PISO-style inner pressure corrections (--correctors=N, FEM-projection
    // path only). One K-solve removes only ~0.5-0.6 of the weak divergence
    // (spectral gap between K and D_fem M^-1 D_fem^T); the leftover
    // re-presents on top of the ramp increment and compounds ~1.2-1.3x/step.
    // Iterating div->solve->correct N times inside the step shrinks the
    // per-step residual ~0.5^N. 1 (default) = single correction, byte-
    // identical to the pre-PISO path.
    int nCorrectors = 1;

    // Ownership map every kernel uses. Always the domain's cached map -- we no
    // longer demote periodic slaves (see setupNSStepper). Kept as a single
    // accessor so all kernels bind through one place.
    const cstone::DeviceVector<uint8_t>& ownershipMap() const {
        return domain.getNodeOwnershipMap();
    }
};

// =============================================================================
// Helpers for the two-matrix Laplacian assembly. Both matrices want the same
// CVFEM Laplacian K (gamma=1), assembled by CvfemHexAssembler::assembleFull
// with zeroed advection inputs. We assemble K once into a temporary buffer,
// then copy it into d_valuesVel (and add M/dt + enforce velocity BC) and into
// d_valuesPre (and enforce single-pin BC) so the two matrices end up with
// different values but the same row/column structure.
// =============================================================================

template<typename KeyType, typename RealType, typename ElementTag = HexTag>
void assembleLaplacian(NSStepper<KeyType, RealType, ElementTag>& s,
                       const cstone::DeviceVector<int>& /*unused*/,
                       cstone::DeviceVector<RealType>& d_valuesOut,
                       CvfemKernelVariant kernelVariant,
                       const RealType* d_gammaNode = nullptr)  // nodal coefficient, null: 1
{
    const auto& d_nodeOwnership = s.ownershipMap();
    const auto& d_conn          = s.domain.getElementToNodeConnectivity();
    const auto& d_x = s.domain.getNodeX();
    const auto& d_y = s.domain.getNodeY();
    const auto& d_z = s.domain.getNodeZ();

    const uint8_t* effectiveOwnership = d_nodeOwnership.data();

    using MatrixT = CSRMatrix<RealType>;
    MatrixT* d_matrix;
    cudaMalloc(&d_matrix, sizeof(MatrixT));
    // numRows = numTotalDofs (matrix is sized for owned + ghost rows so ghost
    // column indices are addressable). numOwnedRows = numOwnedDofs tells the
    // kernel which rows are actually solved + halo-exchanged; scatters into
    // rows >= numOwnedRows would be silent leaks (e.g. periodic slave redirected
    // to a cross-rank master ghost).
    MatrixT h_matrix{s.d_rowPtr.data(), s.d_colInd.data(), d_valuesOut.data(), s.d_diagPtr.data(),
                     s.numTotalDofs, s.nnz, s.numOwnedDofs};
    cudaMemcpy(d_matrix, &h_matrix, sizeof(MatrixT), cudaMemcpyHostToDevice);

    // gamma=1 -> pure Laplacian; all advection inputs zero so assembler doesn't
    // accumulate an advective contribution. RHS unused.
    cstone::DeviceVector<RealType> d_gamma(s.nodeCount, RealType(1));
    if (d_gammaNode != nullptr && s.nodeCount > 0)
        cudaCheckCall(cudaMemcpy(d_gamma.data(), d_gammaNode, s.nodeCount * sizeof(RealType), cudaMemcpyDeviceToDevice));
    cstone::DeviceVector<RealType> d_phi(s.nodeCount, RealType(0));
    cstone::DeviceVector<RealType> d_beta(s.nodeCount, RealType(0));
    cstone::DeviceVector<RealType> d_gphi_x(s.nodeCount, RealType(0));
    cstone::DeviceVector<RealType> d_gphi_y(s.nodeCount, RealType(0));
    cstone::DeviceVector<RealType> d_gphi_z(s.nodeCount, RealType(0));
    cstone::DeviceVector<RealType> d_mdot_zero(s.elementCount * ElemTraits<ElementTag>::ScsPerElem, RealType(0));
    cstone::DeviceVector<RealType> d_rhs_unused(s.numTotalDofs, RealType(0));

    thrust::fill(thrust::device_pointer_cast(d_valuesOut.data()),
                 thrust::device_pointer_cast(d_valuesOut.data() + s.nnz),
                 RealType(0));

    if constexpr (std::is_same_v<ElementTag, HexTag>)
    {
        typename CvfemHexAssembler<KeyType, RealType>::Config config;
        config.blockSize = s.blockSize;
        config.variant   = kernelVariant;

        CvfemHexAssembler<KeyType, RealType>::assembleFull(
            std::get<0>(d_conn).data(), std::get<1>(d_conn).data(), std::get<2>(d_conn).data(),
            std::get<3>(d_conn).data(), std::get<4>(d_conn).data(), std::get<5>(d_conn).data(),
            std::get<6>(d_conn).data(), std::get<7>(d_conn).data(), s.elementCount,
            d_x.data(), d_y.data(), d_z.data(),
            d_gamma.data(), d_phi.data(), d_beta.data(),
            d_gphi_x.data(), d_gphi_y.data(), d_gphi_z.data(),
            d_mdot_zero.data(), s.d_areaVec_x.data(), s.d_areaVec_y.data(), s.d_areaVec_z.data(),
            s.d_node_to_dof.data(), effectiveOwnership, d_matrix, d_rhs_unused.data(), config);
    }
    else
    {
        typename CvfemTetAssembler<KeyType, RealType>::Config tetConfig;
        tetConfig.blockSize = s.blockSize;

        CvfemTetAssembler<KeyType, RealType>::assembleFull(
            std::get<0>(d_conn).data(), std::get<1>(d_conn).data(),
            std::get<2>(d_conn).data(), std::get<3>(d_conn).data(), s.elementCount,
            d_x.data(), d_y.data(), d_z.data(),
            d_gamma.data(), d_phi.data(), d_beta.data(),
            d_gphi_x.data(), d_gphi_y.data(), d_gphi_z.data(),
            d_mdot_zero.data(),
            s.d_node_to_dof.data(), effectiveOwnership, d_matrix, d_rhs_unused.data(), tetConfig);
    }
    cudaDeviceSynchronize();
    cudaFree(d_matrix);
}

// Wrap a CSR (rowPtr/colInd/values) into a SparseMatrix and copy into A.
// numCols = numTotalDofs so ghost columns are addressable; numRows = owned only.
template<typename RealType>
void wrapIntoSparseMatrix(SparseMatrix<int, RealType, cstone::execution::Gpu>& A,
                          int numOwnedDofs, int numTotalDofs, int nnz,
                          const int* d_rowPtr, const int* d_colInd, const RealType* d_values)
{
    A.allocate(numOwnedDofs, numTotalDofs, nnz);
    cudaMemcpy(A.rowOffsetsPtr(), d_rowPtr, (numOwnedDofs + 1) * sizeof(int), cudaMemcpyDeviceToDevice);
    cudaMemcpy(A.colIndicesPtr(), d_colInd, nnz * sizeof(int),                cudaMemcpyDeviceToDevice);
    cudaMemcpy(A.valuesPtr(),     d_values, nnz * sizeof(RealType),           cudaMemcpyDeviceToDevice);
}

// Rebuild the approximate pressure Jacobian from the same frozen coefficients as continuity.
// Apre approximates B Q M^-1 B^T + (rho/dtEff) K_D; bare K supplies its first term.
template<typename KeyType, typename RealType, typename ElementTag>
void refresh_outlet_pressure_operator(NSStepper<KeyType, RealType, ElementTag>& s, RealType rho)
{
    if (s.outletBeta < RealType(0)) return;
    if constexpr (std::is_same_v<ElementTag, TetTag>)
    {
        const auto& ctx = s.vmsCtx;
        if (!ctx.valid || !(ctx.dtEff > RealType(0)) || !(rho > RealType(0))
            || s.d_outlet_pressure_base.size() != size_t(s.nnz))
        {
            std::cerr << "ERROR: outlet pressure operator needs a frozen step context and bare K\n";
            MPI_Abort(MPI_COMM_WORLD, 1);
        }
        auto check_cuda = [](cudaError_t error)
        {
            if (error != cudaSuccess)
            {
                std::cerr << "ERROR: outlet pressure assembly: " << cudaGetErrorString(error) << "\n";
                MPI_Abort(MPI_COMM_WORLD, 1);
            }
        };
        if (s.nnz > 0)
            check_cuda(cudaMemcpy(s.d_valuesPre.data(), s.d_outlet_pressure_base.data(),
                                  size_t(s.nnz) * sizeof(RealType), cudaMemcpyDeviceToDevice));
        const auto cp = connPtrs<ElementTag, KeyType>(s.domain.getElementToNodeConnectivity());
        const auto& ownership = s.ownershipMap();
        const RealType* coefficient = ctx.tauNode.size() == s.nodeCount ? ctx.tauNode.data() : nullptr;
        const RealType rho_over_dt = rho / ctx.dtEff;
        // Owned-row CSR assembly needs halo elements too; no reverse-add follows this scatter.
        if (s.elementCount > 0)
        {
            const int blocks = int((s.elementCount + s.blockSize - 1) / s.blockSize);
            assembleRhieChowSensitivityTetKernel<KeyType, RealType><<<blocks, s.blockSize>>>(
                cp[0], cp[1], cp[2], cp[3],
                s.domain.getNodeX().data(), s.domain.getNodeY().data(), s.domain.getNodeZ().data(),
                s.d_areaVec_x.data(), s.d_areaVec_y.data(), s.d_areaVec_z.data(),
                coefficient, ctx.tauScalar, rho_over_dt,
                s.d_node_to_dof.data(), ownership.data(), s.d_rowPtr.data(), s.d_colInd.data(),
                s.numOwnedDofs, s.d_valuesPre.data(), 0, s.elementCount);
            check_cuda(cudaGetLastError());
        }
        const int num_facets = int(s.d_pressure_tri_element.size());
        int invalid_anchor = 0;
        if (num_facets > 0)
        {
            s.d_outlet_invalid_anchor.resize(1);
            check_cuda(cudaMemset(s.d_outlet_invalid_anchor.data(), 0, sizeof(int)));
            const int blocks = (num_facets + s.blockSize - 1) / s.blockSize;
            assemble_outlet_pressure_sensitivity_kernel<KeyType, RealType><<<blocks, s.blockSize>>>(
                cp[0], cp[1], cp[2], cp[3],
                s.d_pressure_tri_node.data(), s.d_pressure_tri_element.data(), s.d_pressure_tri_opposite.data(),
                s.d_pressure_tri_area_x.data(), s.d_pressure_tri_area_y.data(), s.d_pressure_tri_area_z.data(),
                s.domain.getNodeX().data(), s.domain.getNodeY().data(), s.domain.getNodeZ().data(),
                coefficient, ctx.tauScalar, rho_over_dt,
                s.d_node_to_dof.data(), ownership.data(), s.d_rowPtr.data(), s.d_colInd.data(),
                s.numOwnedDofs, s.numTotalDofs, s.d_valuesPre.data(),
                s.d_outlet_invalid_anchor.data(), num_facets);
            check_cuda(cudaGetLastError());
            // Only the failure flag crosses to the host for MPI; matrix data stay on device.
            check_cuda(cudaMemcpy(&invalid_anchor, s.d_outlet_invalid_anchor.data(),
                                  sizeof(int), cudaMemcpyDeviceToHost));
        }
        int any_invalid_anchor = 0;
        // Empty-facet ranks must join before any rank can publish Apre or enter Hypre.
        MPI_Allreduce(&invalid_anchor, &any_invalid_anchor, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
        if (any_invalid_anchor)
        {
            if (s.rank == 0)
                std::cerr << "ERROR: outlet pressure anchor has unresolved connectivity, a missing DOF, or a missing CSR entry\n";
            MPI_Abort(MPI_COMM_WORLD, 1);
        }
        if (s.numOwnedDofs > 0 && s.d_isPressureBdryDof.size() == size_t(s.numOwnedDofs))
        {
            const int blocks = (s.numOwnedDofs + s.blockSize - 1) / s.blockSize;
            enforceBcMatrixKernel<RealType><<<blocks, s.blockSize>>>(
                s.d_isPressureBdryDof.data(), s.d_rowPtr.data(), s.d_colInd.data(),
                s.d_diagPtr.data(), s.d_valuesPre.data(), s.numOwnedDofs);
            check_cuda(cudaGetLastError());
        }
        // Wrapping copied the values at setup. Refresh the actual matrix without reallocating CSR.
        // Prepared outlet solvers are created after this refresh and expire at step end.
        if (s.nnz > 0)
            check_cuda(cudaMemcpy(s.Apre.valuesPtr(), s.d_valuesPre.data(),
                                  size_t(s.nnz) * sizeof(RealType), cudaMemcpyDeviceToDevice));
    }
}

// =============================================================================
// Bochev-Dohrmann polynomial pressure projection stabilization for Q1 hexes.
// Adds, per element, the symmetric 8x8 matrix
//   S^e_ij = tau * V_e * (delta_ij/8 - 1/64)
// to the (already-assembled) pressure matrix. This is the lumped-mass form
// of the BD stabilizer with Pi(q) = element-mean. The matrix is symmetric,
// has row sum zero (consistent: kills constant-pressure mode), positive
// semidefinite, and adds element-local control of the discrete pressure
// null-space that equal-order CG-FEM cannot otherwise see.
//
// tau has units of [pressure] / [pressure-Poisson]. For (M/dt + nu*K) the
// natural choice is tau = h^2 / (4 * nu * rho); the agent docs use this
// scaling. We pass `tau` already-computed by the caller.
//
// The scatter pattern mirrors CvfemHexAssembler::assembleFull: each (i,j)
// pair of element corners writes to either the diagonal slot (if i and j
// reduce to the same DOF after periodic collapse) or finds the column
// position by binary search and atomicAdds there.
// =============================================================================

template<typename KeyType, typename RealType>
__global__ void assembleBDStabilizationKernel(const KeyType* c0, const KeyType* c1,
                                              const KeyType* c2, const KeyType* c3,
                                              const KeyType* c4, const KeyType* c5,
                                              const KeyType* c6, const KeyType* c7,
                                              const RealType* nodeX,
                                              const RealType* nodeY,
                                              const RealType* nodeZ,
                                              size_t numElements,
                                              const int* nodeToDof,
                                              const uint8_t* ownership,
                                              RealType tau,
                                              const int* rowPtr,
                                              const int* colInd,
                                              const int* diagPtr,
                                              RealType* values)
{
    size_t e = blockIdx.x * blockDim.x + threadIdx.x;
    if (e >= numElements) return;

    KeyType n[8] = {c0[e], c1[e], c2[e], c3[e], c4[e], c5[e], c6[e], c7[e]};

    // Element volume via box approximation: V_e ~ |x7-x0| * |y7-y0| * |z7-z0|.
    // For a uniform hex mesh this is exact; for distorted hexes it's the
    // determinant of the trilinear Jacobian at the element center, an O(1)
    // approximation that suffices for a stabilization parameter.
    RealType V_e;
    {
        RealType x0 = nodeX[n[0]], x6 = nodeX[n[6]];
        RealType y0 = nodeY[n[0]], y6 = nodeY[n[6]];
        RealType z0 = nodeZ[n[0]], z6 = nodeZ[n[6]];
        V_e = fabs((x6 - x0) * (y6 - y0) * (z6 - z0));
    }
    RealType diagCoef = tau * V_e * (RealType(1) / RealType(8) - RealType(1) / RealType(64));
    RealType offCoef  = tau * V_e * (-RealType(1) / RealType(64));

    int dofs[8];
    uint8_t own[8];
    #pragma unroll
    for (int i = 0; i < 8; ++i) { dofs[i] = nodeToDof[n[i]]; own[i] = ownership[n[i]]; }

    #pragma unroll
    for (int i = 0; i < 8; ++i) {
        if (own[i] != 1) continue;
        int row_dof = dofs[i];
        if (row_dof < 0) continue;
        int row_start = rowPtr[row_dof];
        int row_end   = rowPtr[row_dof + 1];
        int diag_pos  = diagPtr[row_dof];

        #pragma unroll
        for (int j = 0; j < 8; ++j) {
            int col_dof = dofs[j];
            if (col_dof < 0) continue;
            RealType v = (i == j) ? diagCoef : offCoef;

            if (col_dof == row_dof) {
                atomicAdd(&values[diag_pos], v);
            } else {
                int lo = row_start, hi = row_end - 1;
                while (lo <= hi) {
                    int mid = (lo + hi) >> 1;
                    int col = colInd[mid];
                    if (col == col_dof) { atomicAdd(&values[mid], v); break; }
                    else if (col < col_dof) lo = mid + 1;
                    else                    hi = mid - 1;
                }
            }
        }
    }
}

// Helper: add BD stabilization to the pressure matrix s.d_valuesPre.
template<typename KeyType, typename RealType, typename ElementTag = HexTag>
void addBochevDohrmannStab(NSStepper<KeyType, RealType, ElementTag>& s, RealType tau)
{
    const auto& d_nodeOwnership = s.ownershipMap();
    const auto& d_conn          = s.domain.getElementToNodeConnectivity();
    const auto& d_x = s.domain.getNodeX();
    const auto& d_y = s.domain.getNodeY();
    const auto& d_z = s.domain.getNodeZ();

    size_t nElem = s.elementCount;
    int blockSize = s.blockSize;
    int grid = int((nElem + blockSize - 1) / blockSize);
    if (grid <= 0) return;

    // BD stabilization is a Q1-hex-specific 8x8 scatter (std::get<7>, 8 corners).
    // Tet pressure stabilization is a separate follow-up; guard so the tet
    // instantiation never touches the 8-column connectivity.
    if constexpr (std::is_same_v<ElementTag, HexTag>)
    {
        assembleBDStabilizationKernel<KeyType, RealType><<<grid, blockSize>>>(
            std::get<0>(d_conn).data(), std::get<1>(d_conn).data(),
            std::get<2>(d_conn).data(), std::get<3>(d_conn).data(),
            std::get<4>(d_conn).data(), std::get<5>(d_conn).data(),
            std::get<6>(d_conn).data(), std::get<7>(d_conn).data(),
            d_x.data(), d_y.data(), d_z.data(),
            nElem, s.d_node_to_dof.data(), d_nodeOwnership.data(),
            tau,
            s.d_rowPtr.data(), s.d_colInd.data(), s.d_diagPtr.data(),
            s.d_valuesPre.data());
        cudaDeviceSynchronize();
    }
}

// =============================================================================
// Setup: builds DOF mapping, sparsity, two matrices, lumped mass, BC mask,
// pressure pin, area vectors. Runs ONCE before the time loop.
// =============================================================================

// ---- the face-flux projection (s.useFaceFlux, mars_face_flux.hpp): host side ----

template<typename KeyType, typename RealType, typename ElementTag>
std::array<const KeyType*, 8> faceFluxConn(NSStepper<KeyType, RealType, ElementTag>& s)
{
    auto cp = connPtrs<ElementTag, KeyType>(s.domain.getElementToNodeConnectivity());
    std::array<const KeyType*, 8> c{};
    for (int i = 0; i < ElemTraits<ElementTag>::NodesPerElem; ++i) c[i] = cp[i];
    return c;
}

template<typename RealType>
void faceFluxZero(cstone::DeviceVector<RealType>& v, size_t n)
{
    v.resize(n);
    if (n > 0) thrust::fill(thrust::device, thrust::device_pointer_cast(v.data()), thrust::device_pointer_cast(v.data() + n), RealType(0));
}

// G of phi (+grad phi) on every local node: owned-element scatter, reverse-add, divide by the
// weights, forward exchange (so the halo elements' faces see their owners' values).
template<typename KeyType, typename RealType, typename ElementTag>
void faceFluxNodalGradient(NSStepper<KeyType, RealType, ElementTag>& s, const RealType* phi,
                           cstone::DeviceVector<RealType>& gx, cstone::DeviceVector<RealType>& gy,
                           cstone::DeviceVector<RealType>& gz)
{
    faceFluxZero(gx, s.nodeCount);
    faceFluxZero(gy, s.nodeCount);
    faceFluxZero(gz, s.nodeCount);
    const auto c           = faceFluxConn(s);
    const size_t startElem = s.domain.startIndex();
    const size_t numLocal  = s.domain.localElementCount();
    if (numLocal > 0)
    {
        faceFluxNodalGradientKernel<KeyType, RealType, ElementTag><<<int((numLocal + s.blockSize - 1) / s.blockSize), s.blockSize>>>(
            c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7], s.domain.getNodeX().data(), s.domain.getNodeY().data(),
            s.domain.getNodeZ().data(), phi, gx.data(), gy.data(), gz.data(), nullptr, startElem, numLocal);
        cudaDeviceSynchronize();
    }
    s.domain.reverseExchangeNodeHaloAdd(gx);
    s.domain.reverseExchangeNodeHaloAdd(gy);
    s.domain.reverseExchangeNodeHaloAdd(gz);
    if (s.nodeCount > 0)
    {
        faceFluxNormalizeKernel<RealType><<<int((s.nodeCount + s.blockSize - 1) / s.blockSize), s.blockSize>>>(
            s.ownershipMap().data(), s.d_faceFluxGradW.data(), gx.data(), gy.data(), gz.data(), s.nodeCount);
        cudaDeviceSynchronize();
    }
    s.domain.exchangeNodeHalo(gx);
    s.domain.exchangeNodeHalo(gy);
    s.domain.exchangeNodeHalo(gz);
}

// Each control volume's net outflow through its interior faces, sum_s sigma_s F_s, owner-complete.
template<typename KeyType, typename RealType, typename ElementTag>
void faceFluxDivergence(NSStepper<KeyType, RealType, ElementTag>& s, cstone::DeviceVector<RealType>& acc)
{
    faceFluxZero(acc, s.nodeCount);
    const auto c           = faceFluxConn(s);
    const size_t numLocal  = s.domain.localElementCount();
    if (numLocal > 0)
    {
        faceFluxScatterKernel<KeyType, ElementTag, RealType><<<int((numLocal + s.blockSize - 1) / s.blockSize), s.blockSize>>>(
            c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7], s.d_faceFlux.data(), acc.data(), s.domain.startIndex(),
            numLocal);
        cudaDeviceSynchronize();
    }
    s.domain.reverseExchangeNodeHaloAdd(acc);
}

// max and sum of |acc| over the owned nodes whose pressure row is free (not an outlet's or the pin).
template<typename KeyType, typename RealType, typename ElementTag>
void faceFluxFreeRowNorms(NSStepper<KeyType, RealType, ElementTag>& s, const cstone::DeviceVector<RealType>& acc,
                          RealType& maxOut, RealType& sumOut, bool withOutletRows = false)
{
    const uint8_t* own  = s.ownershipMap().data();
    const int* n2d      = s.d_node_to_dof.data();
    const uint8_t* pbc  = (!withOutletRows && s.d_isPressureBdryDof.size() == size_t(s.numOwnedDofs))
                              ? s.d_isPressureBdryDof.data() : nullptr;
    const int pin       = s.pressurePinDof;
    const int nOwned    = s.numOwnedDofs;
    const RealType* a   = acc.data();
    auto value = [own, n2d, pbc, pin, nOwned, a] __device__ (size_t i) -> RealType {
        if (own[i] != 1) return RealType(0);
        const int d = n2d[i];
        if (d < 0 || d >= nOwned || d == pin || (pbc && pbc[d])) return RealType(0);
        return a[i] < RealType(0) ? -a[i] : a[i];
    };
    RealType loc[2] = {0, 0};
    if (s.nodeCount > 0)
    {
        loc[0] = mars::transformReduce(thrust::counting_iterator<size_t>(0), thrust::counting_iterator<size_t>(s.nodeCount),
                                       value, RealType(0), thrust::maximum<RealType>());
        loc[1] = mars::transformReduce(thrust::counting_iterator<size_t>(0), thrust::counting_iterator<size_t>(s.nodeCount),
                                       value, RealType(0), thrust::plus<RealType>());
    }
    const MPI_Datatype t = std::is_same<RealType, double>::value ? MPI_DOUBLE : MPI_FLOAT;
    MPI_Allreduce(&loc[0], &maxOut, 1, t, MPI_MAX, MPI_COMM_WORLD);
    MPI_Allreduce(&loc[1], &sumOut, 1, t, MPI_SUM, MPI_COMM_WORLD);
}

// The outlet nodes of the face-flux projection: owned, an outlet pressure DOF, free velocity, a
// nonzero outward opening area. Once.
template<typename KeyType, typename RealType, typename ElementTag>
void faceFluxEnsureOutlets(NSStepper<KeyType, RealType, ElementTag>& s)
{
    if (s.faceFluxOutletsBuilt) return;
    s.faceFluxOutletsBuilt = true;
    s.d_faceFluxOutlet.resize(s.nodeCount);
    if (s.nodeCount > 0)
        thrust::fill(thrust::device, thrust::device_pointer_cast(s.d_faceFluxOutlet.data()),
                     thrust::device_pointer_cast(s.d_faceFluxOutlet.data() + s.nodeCount), uint8_t(0));
    const bool haveArea = s.d_outletAreaVecX.size() == s.nodeCount;
    const bool haveMask = s.d_isPressureBdryDof.size() == size_t(s.numOwnedDofs);
    long long local = 0, global = 0;
    if (haveArea && haveMask && s.nodeCount > 0)
    {
        const uint8_t* own = s.ownershipMap().data();
        const int* n2d     = s.d_node_to_dof.data();
        const uint8_t* pbc = s.d_isPressureBdryDof.data();
        const uint8_t* vbc = s.d_isBdryDof.data();
        const RealType *ax = s.d_outletAreaVecX.data(), *ay = s.d_outletAreaVecY.data(), *az = s.d_outletAreaVecZ.data();
        uint8_t* out       = s.d_faceFluxOutlet.data();
        const int nOwned   = s.numOwnedDofs;
        thrust::for_each(thrust::device, thrust::counting_iterator<size_t>(0), thrust::counting_iterator<size_t>(s.nodeCount),
                         [own, n2d, pbc, vbc, ax, ay, az, out, nOwned] __device__ (size_t i) {
                             const int d = n2d[i];
                             if (own[i] != 1 || d < 0 || d >= nOwned || !pbc[d] || vbc[d]) return;
                             if (ax[i] * ax[i] + ay[i] * ay[i] + az[i] * az[i] > RealType(0)) out[i] = 1;
                         });
        local = thrust::count(thrust::device, thrust::device_pointer_cast(out), thrust::device_pointer_cast(out + s.nodeCount),
                              uint8_t(1));
    }
    MPI_Allreduce(&local, &global, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
    s.faceFluxOutletCount = global;
    if (s.rank == 0)
        std::cout << "face flux: " << global << " outlet nodes with free velocity keep their continuity rows\n";
}

// The face-flux pressure operator: K_gamma (gamma = beta with the penalised projection), no
// Dirichlet rows, the outlets' rows closed by their boundary faces (mars_face_flux.hpp), into Apre.
template<typename KeyType, typename RealType, typename ElementTag>
void faceFluxPressureOperator(NSStepper<KeyType, RealType, ElementTag>& s, const RealType* gamma)
{
    faceFluxEnsureOutlets(s);
    assembleLaplacian<KeyType, RealType, ElementTag>(s, s.d_node_to_dof, s.d_valuesPre, s.laplacianVariant, gamma);
    const auto c = faceFluxConn(s);
    if (s.elementCount > 0)
    {
        faceFluxOutletRowsKernel<KeyType, RealType, ElementTag><<<int((s.elementCount + s.blockSize - 1) / s.blockSize), s.blockSize>>>(
            c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7], s.d_faceFluxOutlet.data(), gamma, s.d_massNode.data(),
            s.d_outletAreaVecX.data(), s.d_outletAreaVecY.data(), s.d_outletAreaVecZ.data(), s.d_areaVec_x.data(),
            s.d_areaVec_y.data(), s.d_areaVec_z.data(), s.d_node_to_dof.data(), s.d_rowPtr.data(), s.d_colInd.data(),
            s.d_valuesPre.data(), s.numOwnedDofs, s.elementCount);
        cudaDeviceSynchronize();
    }
    if (s.nodeCount > 0)
    {
        faceFluxOutletDiagonalKernel<RealType><<<int((s.nodeCount + s.blockSize - 1) / s.blockSize), s.blockSize>>>(
            s.d_faceFluxOutlet.data(), gamma, s.d_massNode.data(), s.d_outletAreaVecX.data(), s.d_outletAreaVecY.data(),
            s.d_outletAreaVecZ.data(), s.d_node_to_dof.data(), s.d_diagPtr.data(), s.d_valuesPre.data(), s.numOwnedDofs,
            s.nodeCount);
        cudaCheckError();
        cudaCheckCall(cudaDeviceSynchronize());
    }
    // The gauge without outlets (validateFaceFlux): the pin is a real row here, as its RHS is zeroed.
    if (s.pressurePinDof >= 0)
    {
        enforcePinRowMatrixKernel<RealType><<<1, 1>>>(s.pressurePinDof, s.d_rowPtr.data(), s.d_colInd.data(),
                                                      s.d_diagPtr.data(), s.d_valuesPre.data());
        cudaCheckError();
    }
    if (s.nnz > 0)
        cudaCheckCall(cudaMemcpy(s.Apre.valuesPtr(), s.d_valuesPre.data(), size_t(s.nnz) * sizeof(RealType),
                                 cudaMemcpyDeviceToDevice));
    cudaCheckCall(cudaDeviceSynchronize());
    s.faceFluxOperatorBuilt = true;
}

// g += (target - phi) A_b / V at the outlet nodes (targetDof null: 0).
template<typename KeyType, typename RealType, typename ElementTag>
void faceFluxCloseGradient(NSStepper<KeyType, RealType, ElementTag>& s, const RealType* phi, const RealType* targetDof,
                           cstone::DeviceVector<RealType>& gx, cstone::DeviceVector<RealType>& gy,
                           cstone::DeviceVector<RealType>& gz)
{
    faceFluxEnsureOutlets(s);
    if (s.nodeCount == 0 || s.d_outletAreaVecX.size() != s.nodeCount) return;
    faceFluxOutletGradientKernel<RealType><<<int((s.nodeCount + s.blockSize - 1) / s.blockSize), s.blockSize>>>(
        s.d_faceFluxOutlet.data(), phi, targetDof, s.d_node_to_dof.data(), s.d_massNode.data(), s.d_outletAreaVecX.data(),
        s.d_outletAreaVecY.data(), s.d_outletAreaVecZ.data(), gx.data(), gy.data(), gz.data(), s.numOwnedDofs, s.nodeCount);
    cudaDeviceSynchronize();
}

// acc -= scale beta_i |A_b,i|^2 / V_i dp_i at the outlet nodes, dp the target's change this step
// (d_faceFluxTargetDelta; nothing without one): the known part of the outlet rows' closure.
template<typename KeyType, typename RealType, typename ElementTag>
void faceFluxAddOutletTargetChange(NSStepper<KeyType, RealType, ElementTag>& s, const RealType scale,
                                   cstone::DeviceVector<RealType>& acc)
{
    faceFluxEnsureOutlets(s);
    if (s.nodeCount == 0 || s.d_outletAreaVecX.size() != s.nodeCount || s.d_faceFluxTargetDelta.size() != size_t(s.numOwnedDofs))
        return;
    const uint8_t*  outlet = s.d_faceFluxOutlet.data();
    const RealType* dp     = s.d_faceFluxTargetDelta.data();
    const RealType* beta   = s.penalisedProjection && s.d_penaltyBeta.size() == s.nodeCount ? s.d_penaltyBeta.data() : nullptr;
    const RealType* V      = s.d_massNode.data();
    const RealType *ax = s.d_outletAreaVecX.data(), *ay = s.d_outletAreaVecY.data(), *az = s.d_outletAreaVecZ.data();
    const int*      n2d    = s.d_node_to_dof.data();
    const int       nOwned = s.numOwnedDofs;
    RealType*       a      = acc.data();
    thrust::for_each(thrust::device, thrust::counting_iterator<size_t>(0), thrust::counting_iterator<size_t>(s.nodeCount),
                     [=] __device__(size_t i) {
                         if (!outlet[i]) return;
                         const int r = n2d[i];
                         if (r < 0 || r >= nOwned) return;
                         const RealType b = beta ? beta[i] : RealType(1);
                         a[i] -= scale * b * (ax[i] * ax[i] + ay[i] * ay[i] + az[i] * az[i]) / V[i] * dp[r];
                     });
    cudaCheckError();
}

// acc += u . A_b at the outlet nodes.
template<typename KeyType, typename RealType, typename ElementTag>
void faceFluxAddOutletFlux(NSStepper<KeyType, RealType, ElementTag>& s, const RealType* u, const RealType* v,
                           const RealType* w, cstone::DeviceVector<RealType>& acc)
{
    faceFluxEnsureOutlets(s);
    if (s.nodeCount == 0 || s.d_outletAreaVecX.size() != s.nodeCount) return;
    faceFluxOutletFluxKernel<RealType><<<int((s.nodeCount + s.blockSize - 1) / s.blockSize), s.blockSize>>>(
        s.d_faceFluxOutlet.data(), u, v, w, s.d_outletAreaVecX.data(), s.d_outletAreaVecY.data(),
        s.d_outletAreaVecZ.data(), acc.data(), s.nodeCount);
    cudaDeviceSynchronize();
}

template<typename KeyType, typename RealType, typename ElementTag>
void compute_pressure_increment_gradient(NSStepper<KeyType, RealType, ElementTag>& s, bool report_rms = true);

// Once, before the first face-flux pressure solve: the face form of K_gamma against the assembled
// pressure matrix on a smooth non-linear field, over every row but the pin. At an outlet node the
// row is the face form minus beta_i g_i . A_b, g the corrector's own nodal gradient of the field
// (compute_pressure_increment_gradient and the outlet closure), so the outlet rows check that the
// operator matches the corrector's boundary flux as well. They must agree to round-off, or the
// corrected flux is not divergence-free.
template<typename KeyType, typename RealType, typename ElementTag>
void faceFluxSelfCheck(NSStepper<KeyType, RealType, ElementTag>& s)
{
    const auto& X = s.domain.getNodeX();
    const auto& Y = s.domain.getNodeY();
    const auto& Z = s.domain.getNodeZ();
    // A smooth field on the domain's scale (every rank evaluates the same shared nodes alike).
    RealType lo[3] = {0, 0, 0}, hi[3] = {0, 0, 0};
    if (s.nodeCount > 0)
    {
        const RealType* P[3] = {X.data(), Y.data(), Z.data()};
        for (int a = 0; a < 3; ++a)
        {
            auto mm = thrust::minmax_element(thrust::device, thrust::device_pointer_cast(P[a]),
                                             thrust::device_pointer_cast(P[a] + s.nodeCount));
            lo[a]   = *mm.first;
            hi[a]   = *mm.second;
        }
    }
    RealType glo[3], ghi[3];
    const MPI_Datatype t = std::is_same<RealType, double>::value ? MPI_DOUBLE : MPI_FLOAT;
    MPI_Allreduce(lo, glo, 3, t, MPI_MIN, MPI_COMM_WORLD);
    MPI_Allreduce(hi, ghi, 3, t, MPI_MAX, MPI_COMM_WORLD);
    const RealType L = std::max({ghi[0] - glo[0], ghi[1] - glo[1], ghi[2] - glo[2], RealType(1e-30)});
    cstone::DeviceVector<RealType> phi(s.nodeCount);
    if (s.nodeCount > 0)
    {
        const RealType *x = X.data(), *y = Y.data(), *z = Z.data();
        const RealType k  = RealType(7.3) / L;
        thrust::transform(thrust::device, thrust::counting_iterator<size_t>(0), thrust::counting_iterator<size_t>(s.nodeCount),
                          thrust::device_pointer_cast(phi.data()), [x, y, z, k] __device__ (size_t i) -> RealType {
                              return sin(k * x[i] + RealType(0.3)) * cos(RealType(0.7) * k * y[i]) +
                                     RealType(0.5) * sin(RealType(1.3) * k * z[i] + k * x[i]);
                          });
    }
    // face form, owned elements, reverse-added
    cstone::DeviceVector<RealType> acc;
    faceFluxZero(acc, s.nodeCount);
    const RealType* gamma  = s.penalisedProjection ? s.d_penaltyBeta.data() : nullptr;
    const auto c           = faceFluxConn(s);
    const size_t numLocal  = s.domain.localElementCount();
    if (numLocal > 0)
    {
        faceFluxLaplacianKernel<KeyType, RealType, ElementTag><<<int((numLocal + s.blockSize - 1) / s.blockSize), s.blockSize>>>(
            c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7], X.data(), Y.data(), Z.data(), phi.data(), gamma,
            s.d_areaVec_x.data(), s.d_areaVec_y.data(), s.d_areaVec_z.data(), acc.data(), s.domain.startIndex(), numLocal);
        cudaDeviceSynchronize();
    }
    s.domain.reverseExchangeNodeHaloAdd(acc);
    // the outlet rows: - beta_i g_i . A_b with the corrector's gradient of phi (owned nodes, after the fold)
    faceFluxEnsureOutlets(s);
    if (s.nodeCount > 0 && s.d_outletAreaVecX.size() == s.nodeCount)
    {
        std::swap(s.d_phi, phi);
        compute_pressure_increment_gradient<KeyType, RealType, ElementTag>(s, false);
        faceFluxCloseGradient<KeyType, RealType, ElementTag>(s, s.d_phi.data(), nullptr, s.d_gradPhix, s.d_gradPhiy,
                                                             s.d_gradPhiz);
        std::swap(s.d_phi, phi);
        const uint8_t* outlet = s.d_faceFluxOutlet.data();
        const RealType *gx = s.d_gradPhix.data(), *gy = s.d_gradPhiy.data(), *gz = s.d_gradPhiz.data();
        const RealType *ax = s.d_outletAreaVecX.data(), *ay = s.d_outletAreaVecY.data(), *az = s.d_outletAreaVecZ.data();
        RealType* a           = acc.data();
        thrust::for_each(thrust::device, thrust::counting_iterator<size_t>(0), thrust::counting_iterator<size_t>(s.nodeCount),
                         [outlet, gamma, gx, gy, gz, ax, ay, az, a] __device__ (size_t i) {
                             if (!outlet[i]) return;
                             const RealType b = gamma ? gamma[i] : RealType(1);
                             a[i] -= b * (gx[i] * ax[i] + gy[i] * ay[i] + gz[i] * az[i]);
                         });
    }
    // the assembled K on the DOF vector of phi
    cstone::DeviceVector<RealType> xDof, yDof;
    faceFluxZero(xDof, size_t(s.numTotalDofs));
    faceFluxZero(yDof, size_t(s.numOwnedDofs));
    if (s.nodeCount > 0)
    {
        const int* n2d   = s.d_node_to_dof.data();
        const RealType* p = phi.data();
        RealType* xd      = xDof.data();
        const int nTot    = s.numTotalDofs;
        thrust::for_each(thrust::device, thrust::counting_iterator<size_t>(0), thrust::counting_iterator<size_t>(s.nodeCount),
                         [n2d, p, xd, nTot] __device__ (size_t i) {
                             const int d = n2d[i];
                             if (d >= 0 && d < nTot) xd[d] = p[i];
                         });
    }
    if (s.numOwnedDofs > 0)
    {
        faceFluxCsrApplyKernel<RealType><<<(s.numOwnedDofs + s.blockSize - 1) / s.blockSize, s.blockSize>>>(
            s.d_rowPtr.data(), s.d_colInd.data(), s.Apre.valuesPtr(), xDof.data(), yDof.data(), s.numOwnedDofs);
        cudaDeviceSynchronize();
    }
    // |face form - K phi| over the free rows, against |K phi|
    cstone::DeviceVector<RealType> diff, ref;
    faceFluxZero(diff, s.nodeCount);
    faceFluxZero(ref, s.nodeCount);
    if (s.nodeCount > 0)
    {
        const int* n2d    = s.d_node_to_dof.data();
        const uint8_t* own = s.ownershipMap().data();
        const RealType* a = acc.data();
        const RealType* yd = yDof.data();
        RealType *dd = diff.data(), *rr = ref.data();
        const int nOwned  = s.numOwnedDofs;
        thrust::for_each(thrust::device, thrust::counting_iterator<size_t>(0), thrust::counting_iterator<size_t>(s.nodeCount),
                         [n2d, own, a, yd, dd, rr, nOwned] __device__ (size_t i) {
                             const int d = n2d[i];
                             if (own[i] != 1 || d < 0 || d >= nOwned) return;
                             dd[i] = a[i] - yd[d];
                             rr[i] = yd[d];
                         });
    }
    RealType dMax, dSum, rMax, rSum;
    faceFluxFreeRowNorms(s, diff, dMax, dSum, true);
    faceFluxFreeRowNorms(s, ref, rMax, rSum, true);
    const RealType rel = rMax > RealType(0) ? dMax / rMax : dMax;
    if (s.rank == 0)
        std::cout << "face flux: self-check of K's face form against the assembled K: max |difference| / max |K phi| = "
                  << std::scientific << rel << std::defaultfloat << (rel < RealType(1e-10) ? " (ok)" : " (MISMATCH)") << "\n";
    if (!(rel < RealType(1e-10)))
    {
        if (s.rank == 0)
            std::cerr << "ERROR: face flux: the corrector's face form does not reproduce the pressure operator\n";
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
}

// Free-slip walls, at setup (after the velocity matrices are wrapped): per axis, the slip nodes' mask
// (the union of every rank's list, halo-complete, without the full Dirichlet nodes) and its owned
// DOFs. Collective. Throws std::invalid_argument on every rank unless the BCs are the pump's.
template<typename KeyType, typename RealType, typename ElementTag>
void setupSlipWalls(NSStepper<KeyType, RealType, ElementTag>& s)
{
    bool any = false;
    long long counts[3] = {0, 0, 0};
    for (int a = 0; a < 3; ++a)
    {
        int local = s.slipNodes[a].empty() ? 0 : 1, global = 0;
        MPI_Allreduce(&local, &global, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
        s.slipActive[a] = global != 0;
        any             = any || s.slipActive[a];
    }
    if (!any) return;
    if (s.bcKind != NSStepper<KeyType, RealType, ElementTag>::BCKind::Pump || s.d_isBdryNode.size() != s.nodeCount)
        throw std::invalid_argument("slip walls need the pump boundary conditions (BCKind::Pump)");
    const auto& own = s.ownershipMap();
    for (int a = 0; a < 3; ++a)
    {
        if (!s.slipActive[a]) continue;
        // The union of the ranks' lists: ghosts add to their owners, owners publish.
        std::vector<RealType> h(s.nodeCount, RealType(0));
        for (int li : s.slipNodes[a])
            if (li >= 0 && size_t(li) < s.nodeCount) h[li] = RealType(1);
        cstone::DeviceVector<RealType> proxy(s.nodeCount);
        if (s.nodeCount > 0)
            cudaCheckCall(cudaMemcpy(proxy.data(), h.data(), s.nodeCount * sizeof(RealType), cudaMemcpyHostToDevice));
        s.domain.reverseExchangeNodeHaloAdd(proxy);
        s.domain.exchangeNodeHalo(proxy);
        s.d_isSlipNode[a].resize(s.nodeCount);
        s.d_isSlipDof[a].resize(s.numOwnedDofs);
        if (s.numOwnedDofs > 0)
            thrust::fill(thrust::device_pointer_cast(s.d_isSlipDof[a].data()),
                         thrust::device_pointer_cast(s.d_isSlipDof[a].data() + s.numOwnedDofs), uint8_t(0));
        const RealType* m   = proxy.data();
        const uint8_t* full = s.d_isBdryNode.data();
        const uint8_t* o    = own.data();
        const int* n2d      = s.d_node_to_dof.data();
        uint8_t* node       = s.d_isSlipNode[a].data();
        uint8_t* dof        = s.d_isSlipDof[a].data();
        const int nOwned    = s.numOwnedDofs;
        thrust::for_each(thrust::device, thrust::counting_iterator<size_t>(0), thrust::counting_iterator<size_t>(s.nodeCount),
                         [m, full, o, n2d, node, dof, nOwned] __device__ (size_t i) {
                             const uint8_t on = (m[i] > RealType(0.5) && !full[i]) ? 1 : 0;
                             node[i]          = on;
                             const int d      = n2d[i];
                             if (on && o[i] == 1 && d >= 0 && d < nOwned) dof[d] = 1;
                         });
        cudaCheckError();
        counts[a] = s.numOwnedDofs > 0
                        ? thrust::count(thrust::device, thrust::device_pointer_cast(dof),
                                        thrust::device_pointer_cast(dof + s.numOwnedDofs), uint8_t(1))
                        : 0;
    }
    MPI_Allreduce(MPI_IN_PLACE, counts, 3, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
    wrapIntoSparseMatrix<RealType>(s.AvelSlip, s.numOwnedDofs, s.numTotalDofs, s.nnz, s.d_rowPtr.data(),
                                   s.d_colInd.data(), s.d_valuesVel.data());
    cudaCheckCall(cudaDeviceSynchronize());
    if (s.rank == 0)
        std::cout << "  slip walls: " << counts[0] << " nodes with u = 0, " << counts[1] << " with v = 0, " << counts[2]
                  << " with w = 0 (the other components free)\n";
}

// Free-slip walls: the component normal to each slip plane set to 0 on every local node of it.
template<typename KeyType, typename RealType, typename ElementTag>
void applySlipWalls(NSStepper<KeyType, RealType, ElementTag>& s, RealType* u, RealType* v, RealType* w)
{
    RealType* q[3] = {u, v, w};
    for (int a = 0; a < 3; ++a)
    {
        if (!s.slipActive[a] || s.nodeCount == 0) continue;
        const uint8_t* m = s.d_isSlipNode[a].data();
        RealType* c      = q[a];
        thrust::for_each(thrust::device, thrust::counting_iterator<size_t>(0), thrust::counting_iterator<size_t>(s.nodeCount),
                         [m, c] __device__ (size_t i) {
                             if (m[i]) c[i] = RealType(0);
                         });
        cudaCheckError();
    }
}

// Face flux: the stored flux F from the current nodal velocity (u . A per sub-control surface, no
// Rhie-Chow bracket). Setup leaves F = 0, which is right for a fluid at rest; a caller that sets an
// initial velocity calls this after it, or the first step's face-flux convection sees no flow.
// Collective: the velocity's ghosts are refreshed first, so its owned values are enough.
template<typename KeyType, typename RealType, typename ElementTag>
void initFaceFluxFromVelocity(NSStepper<KeyType, RealType, ElementTag>& s)
{
    if (!s.useFaceFlux) return;
    s.domain.exchangeNodeHalo(s.d_u);
    s.domain.exchangeNodeHalo(s.d_v);
    s.domain.exchangeNodeHalo(s.d_w);
    if (s.elementCount == 0) return;
    const auto c = faceFluxConn(s);
    // coefRC = 0: the pressure and its gradient are not used (any valid node arrays).
    faceFluxPredictKernel<KeyType, RealType, ElementTag><<<int((s.elementCount + s.blockSize - 1) / s.blockSize), s.blockSize>>>(
        c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7], s.domain.getNodeX().data(), s.domain.getNodeY().data(),
        s.domain.getNodeZ().data(), s.d_u.data(), s.d_v.data(), s.d_w.data(), s.d_u.data(), s.d_u.data(), s.d_v.data(),
        s.d_w.data(), nullptr, s.d_areaVec_x.data(), s.d_areaVec_y.data(), s.d_areaVec_z.data(), RealType(0), 1, 0,
        nullptr, nullptr, nullptr, nullptr, s.d_faceFlux.data(), s.elementCount);
    cudaCheckError();
    cudaCheckCall(cudaDeviceSynchronize());
}

// Whether the pressure has a prescribed level: a Dirichlet pressure row (a prescribed opening pressure,
// a masked outlet) on some rank. Collective; cached after the first call (the mask is set at setup).
// A pin is not counted: it fixes an arbitrary level (pressureIncrementMean).
template<typename KeyType, typename RealType, typename ElementTag>
bool pressureHasGauge(NSStepper<KeyType, RealType, ElementTag>& s)
{
    if (s.pressureGauged < 0)
    {
        int local = 0;
        if (s.numOwnedDofs > 0 && s.d_isPressureBdryDof.size() == size_t(s.numOwnedDofs))
            local = thrust::count(thrust::device, thrust::device_pointer_cast(s.d_isPressureBdryDof.data()),
                                  thrust::device_pointer_cast(s.d_isPressureBdryDof.data() + s.numOwnedDofs),
                                  uint8_t(1)) > 0
                        ? 1
                        : 0;
        int global = 0;
        MPI_Allreduce(&local, &global, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
        s.pressureGauged = global;
    }
    return s.pressureGauged != 0;
}

template<typename KeyType, typename RealType, typename ElementTag = HexTag>
void setupNSStepper(NSStepper<KeyType, RealType, ElementTag>& s,
                    RealType nu,
                    RealType dt,
                    CvfemKernelVariant kernelVariant)
{
    // Live-print each setup lap on rank 0; the final report still summarizes.
    PhaseTimer pt(/*sync=*/true, /*liveRank=*/0);

    s.nodeCount    = s.domain.getNodeCount();
    s.elementCount = s.domain.getElementCount();

    // Optional one-shot diagnostic: count halo elements per rank and how many
    // touch the periodic-min faces. Confirms cstone delivers periodic-image
    // halo elements (verified yes on cube16/4-rank: 1238 halo elements touch
    // min-faces). Set MARS_PERIODIC_HALO_DBG=1 to enable.
    // Hex-only: the lambda spells std::get<7> and a fixed n[8]; a runtime
    // `if` would still INSTANTIATE that on the 4-tuple tet domain. if constexpr
    // keeps it out of the tet compile entirely.
    if constexpr (std::is_same_v<ElementTag, HexTag>)
    if (std::getenv("MARS_PERIODIC_HALO_DBG") != nullptr)
    {
        size_t startE  = s.domain.startIndex();
        size_t endE    = s.domain.endIndex();
        size_t numOwn  = endE - startE;
        size_t numHalo = s.elementCount > numOwn ? s.elementCount - numOwn : 0;

        // Local bbox + Allreduce to get global box (s.xmin etc. not yet set).
        const auto& d_cn = s.domain.getElementToNodeConnectivity();
        const auto& d_x  = s.domain.getNodeX();
        const auto& d_y  = s.domain.getNodeY();
        const auto& d_z  = s.domain.getNodeZ();
        RealType lxmin = mars::reduce(d_x.data(), d_x.data() + s.nodeCount, RealType(1e30),  thrust::minimum<RealType>());
        RealType lxmax = mars::reduce(d_x.data(), d_x.data() + s.nodeCount, RealType(-1e30), thrust::maximum<RealType>());
        RealType lymin = mars::reduce(d_y.data(), d_y.data() + s.nodeCount, RealType(1e30),  thrust::minimum<RealType>());
        RealType lymax = mars::reduce(d_y.data(), d_y.data() + s.nodeCount, RealType(-1e30), thrust::maximum<RealType>());
        RealType lzmin = mars::reduce(d_z.data(), d_z.data() + s.nodeCount, RealType(1e30),  thrust::minimum<RealType>());
        RealType lzmax = mars::reduce(d_z.data(), d_z.data() + s.nodeCount, RealType(-1e30), thrust::maximum<RealType>());
        RealType xmin, xmax, ymin, ymax, zmin, zmax;
        MPI_Datatype mpiType = std::is_same<RealType, double>::value ? MPI_DOUBLE : MPI_FLOAT;
        MPI_Allreduce(&lxmin, &xmin, 1, mpiType, MPI_MIN, MPI_COMM_WORLD);
        MPI_Allreduce(&lxmax, &xmax, 1, mpiType, MPI_MAX, MPI_COMM_WORLD);
        MPI_Allreduce(&lymin, &ymin, 1, mpiType, MPI_MIN, MPI_COMM_WORLD);
        MPI_Allreduce(&lymax, &ymax, 1, mpiType, MPI_MAX, MPI_COMM_WORLD);
        MPI_Allreduce(&lzmin, &zmin, 1, mpiType, MPI_MIN, MPI_COMM_WORLD);
        MPI_Allreduce(&lzmax, &zmax, 1, mpiType, MPI_MAX, MPI_COMM_WORLD);
        RealType eps  = RealType(1e-3) * std::max({xmax - xmin, ymax - ymin, zmax - zmin});

        long long localOnMin = 0;
        if (numHalo > 0)
        {
            localOnMin = mars::countIf(
                thrust::counting_iterator<size_t>(0),
                thrust::counting_iterator<size_t>(s.elementCount),
                [startE, endE,
                 c0 = std::get<0>(d_cn).data(), c1 = std::get<1>(d_cn).data(),
                 c2 = std::get<2>(d_cn).data(), c3 = std::get<3>(d_cn).data(),
                 c4 = std::get<4>(d_cn).data(), c5 = std::get<5>(d_cn).data(),
                 c6 = std::get<6>(d_cn).data(), c7 = std::get<7>(d_cn).data(),
                 x = d_x.data(), y = d_y.data(), z = d_z.data(),
                 xmin, ymin, zmin, eps]
                __device__ (size_t e) -> bool {
                    if (e >= startE && e < endE) return false;
                    KeyType n[8] = {c0[e], c1[e], c2[e], c3[e],
                                    c4[e], c5[e], c6[e], c7[e]};
                    for (int i = 0; i < 8; ++i)
                    {
                        if (fabs(double(x[n[i]] - xmin)) < double(eps) ||
                            fabs(double(y[n[i]] - ymin)) < double(eps) ||
                            fabs(double(z[n[i]] - zmin)) < double(eps))
                            return true;
                    }
                    return false;
                });
        }

        long long lOwn  = (long long)numOwn;
        long long lHalo = (long long)numHalo;
        long long gOwn = 0, gHalo = 0, gOnMin = 0;
        MPI_Reduce(&lOwn,       &gOwn,   1, MPI_LONG_LONG, MPI_SUM, 0, MPI_COMM_WORLD);
        MPI_Reduce(&lHalo,      &gHalo,  1, MPI_LONG_LONG, MPI_SUM, 0, MPI_COMM_WORLD);
        MPI_Reduce(&localOnMin, &gOnMin, 1, MPI_LONG_LONG, MPI_SUM, 0, MPI_COMM_WORLD);
        if (s.rank == 0)
        {
            std::cout << "[DBG halo] sum owned=" << gOwn
                      << " sum halo=" << gHalo
                      << " sum halo-on-min-face=" << gOnMin
                      << "  (rank0 own=" << lOwn << " halo=" << lHalo
                      << " onMin=" << localOnMin << ")\n";
        }
    }

    // Ownership: normally the domain's cached map. For PERIODIC multi-rank we
    // Periodic slaves are NOT demoted. MARS's multi-rank matrix-assembly
    // invariant requires every owned DOF to receive all its element stiffness
    // locally (the assembler loops over cstone's halo-extended element set and
    // scatters owned rows only -- no cross-rank matrix coupling). With the
    // periodic cstone Box, the periodic-image element + master node arrive in
    // each rank's halo, so a periodic master's owned row is filled on its
    // owner rank exactly as for an interior node. Slaves keep ownership=1 and
    // the DOF collapse below identifies slave_dof with the (now locally
    // present, owned-or-halo) master_dof. Demoting slaves broke this invariant
    // (under-filled master rows -> velocity CG NaN), so we use the domain's
    // ownership map unchanged.
    const auto& d_nodeOwnership = s.domain.getNodeOwnershipMap();

    const auto& d_conn          = s.domain.getElementToNodeConnectivity();
    s.domain.cacheNodeCoordinates();
    const auto& d_x = s.domain.getNodeX();
    const auto& d_y = s.domain.getNodeY();
    const auto& d_z = s.domain.getNodeZ();
    pt.lap("lazy domain prep");

    // DOF mapping: owned -> [0, numOwnedDofs); ghost -> [numOwnedDofs, nodeCount).
    s.d_node_to_dof.resize(s.nodeCount);
    s.numOwnedDofs = buildDofMapping<KeyType>(d_nodeOwnership.data(), s.d_node_to_dof.data(), s.nodeCount);
    s.numTotalDofs = static_cast<int>(s.nodeCount);

    // PERIODIC DOF COLLAPSE: a slave node shares its master's DOF index, then
    // we COMPACT the DOF numbering so there are no orphan rows. After this:
    //   - nodeToDof[slave] = nodeToDof[master]  (only for LOCAL-OWNED masters)
    //   - all surviving DOF indices are dense in [0, nLive)
    //   - s.numOwnedDofs = nLive
    //
    // MULTI-RANK: we ONLY collapse a slave onto its master when the master is
    // locally OWNED (own==1). Then the merged DOF is a real owned row on this
    // rank and the assembler fills it from the local halo-extended element set.
    //
    // When the master is a REMOTE node (present only as a periodic-halo ghost
    // here, own!=1), we do NOT collapse: the slave keeps its own owned DOF.
    // The slave and the remote master are the same periodic point but each
    // rank owns its own copy's row -- exactly how cstone treats any shared
    // node. cstone's periodic element halo fills each owned row locally, and
    // exchangeNodeHalo keeps the slave's value synced to the master's owner.
    // Collapsing across ranks would point the slave at a ghost DOF (out of the
    // owned range) and orphan its row -> velocity CG NaN (the bug we hit).
    if (s.bcKind == NSStepper<KeyType, RealType, ElementTag>::BCKind::Periodic && s.periodicMap)
    {
        const int* d_partner = s.periodicMap->d_periodicPartner.data();
        const uint8_t* d_own = d_nodeOwnership.data();
        int* d_n2d           = s.d_node_to_dof.data();
        size_t nNodes        = s.nodeCount;
        int numOwned         = s.numOwnedDofs;

        // Pass 1: redirect slave -> master DOF ONLY for SAME-RANK pairs (both
        // the slave and the master are locally owned). Cross-rank pairs (only
        // one is owned, the other is a ghost via cstone's periodic-image halo)
        // are NOT collapsed. Doing so would break the matrix symmetry:
        //   - On rank A (slave owner, master is ghost): the slave row would
        //     have a column for the master-ghost, but rank D's master row
        //     would lose its column for the slave-ghost (because the redirect
        //     maps slave-ghost-DOF back onto master-owned-DOF, eliminating
        //     the off-diagonal slot).
        //
        // For cross-rank pairs, each owner keeps its own owned DOF and its
        // own row. The slave-master identity is enforced post-solve via
        // crossRankPeriodicBroadcastDof: x[slave_on_A] := x[master_owned_on_D].
        // The matrix stays SPD with paired (slave,master) and (master,slave)
        // off-diagonal entries on the two ranks.
        std::cerr << "[collapse-trace rank=" << s.rank << "] entering Pass 1, nNodes=" << nNodes << " numOwned=" << numOwned << std::endl;
        cstone::DeviceVector<int> d_oldDof(s.d_node_to_dof);
        thrust::for_each(thrust::device,
                         thrust::counting_iterator<size_t>(0),
                         thrust::counting_iterator<size_t>(nNodes),
                         [d_partner, d_old = d_oldDof.data(), d_n2d, d_own]
                         __device__ (size_t i) {
                             int master = d_partner[i];
                             // Same-rank pair only: BOTH the current node (slave)
                             // and the master must be locally owned.
                             if (master >= 0 && d_own[master] == 1 && d_own[i] == 1)
                                 d_n2d[i] = d_old[master];
                         });
        cudaDeviceSynchronize();
        std::cerr << "[collapse-trace rank=" << s.rank << "] Pass 1 done" << std::endl;

        // Pass 2: mark live DOFs.
        cstone::DeviceVector<int> d_isLive(numOwned, 0);
        thrust::for_each(thrust::device,
                         thrust::counting_iterator<size_t>(0),
                         thrust::counting_iterator<size_t>(nNodes),
                         [d_n2d, d_live = d_isLive.data(), numOwned,
                          d_own = d_nodeOwnership.data()] __device__ (size_t i) {
                             if (d_own[i] != 1) return;
                             int dof = d_n2d[i];
                             if (dof >= 0 && dof < numOwned) d_live[dof] = 1;
                         });
        cudaDeviceSynchronize();
        std::cerr << "[collapse-trace rank=" << s.rank << "] Pass 2 done" << std::endl;

        // Pass 3: compact map: compact[old_dof] = prefix-sum of d_isLive.
        cstone::DeviceVector<int> d_compact(numOwned, -1);
        thrust::exclusive_scan(thrust::device, thrust::device_pointer_cast(d_isLive.data()), thrust::device_pointer_cast(d_isLive.data() + d_isLive.size()),
                               thrust::device_pointer_cast(d_compact.data()));
        // For orphan DOFs we leave compact = scan value but they will be
        // unreachable from nodeToDof, so it doesn't matter. Mark them -1
        // explicitly for safety so any stale lookup is detected.
        thrust::transform(thrust::device,
                          thrust::device_pointer_cast(d_isLive.data()), thrust::device_pointer_cast(d_isLive.data() + d_isLive.size()),
                          thrust::device_pointer_cast(d_compact.data()), thrust::device_pointer_cast(d_compact.data()),
                          [] __device__ (int live, int idx) {
                              return live ? idx : -1;
                          });
        cudaDeviceSynchronize();

        int nLive = int(mars::reduce(thrust::device_pointer_cast(d_isLive.data()), thrust::device_pointer_cast(d_isLive.data() + d_isLive.size()), 0));
        std::cerr << "[collapse-trace rank=" << s.rank << "] Pass 3 done, nLive=" << nLive << std::endl;

        // Pass 4: rewrite nodeToDof through the compact map.
        // - Owned nodes whose dof is in [0, numOwned): apply compact[].
        // - Owned slaves whose Pass-1 redirect put them at a ghost dof
        //   (>= numOwned, cross-rank periodic case): skip; the ghost dof is
        //   already in the post-compact ghost range [nLive, numTotalDofs)
        //   semantically because d_n2d ghost slots don't get renumbered and
        //   cstone halo exchange writes the ghost dof slot from the master
        //   owner's owned-dof slot (which IS in [0, nLive_remote) on the
        //   master rank). This works because we never reorder the ghost-dof
        //   slots themselves -- only the owned slots compact.
        thrust::for_each(thrust::device,
                         thrust::counting_iterator<size_t>(0),
                         thrust::counting_iterator<size_t>(nNodes),
                         [d_n2d, d_comp = d_compact.data(), numOwned,
                          d_own = d_nodeOwnership.data()] __device__ (size_t i) {
                             int dof = d_n2d[i];
                             if (dof >= 0 && dof < numOwned && d_own[i] == 1)
                                 d_n2d[i] = d_comp[dof];
                         });
        cudaDeviceSynchronize();

        s.numOwnedDofs = nLive;
        {
            // Per-rank print: cross-rank slaves only show on the slave-owner rank,
            // not rank 0. Keep all ranks visible to verify Pass-1 redirect coverage.
            int nOrphan = numOwned - nLive;
            std::cout << "  [rank " << s.rank << "] periodic DOF collapse: "
                      << nOrphan << " slave DOFs collapsed -> "
                      << nLive << " active equations (was " << numOwned << ")\n";
        }
    }
    pt.lap("DOF mapping");

    // DIAGNOSTIC: owned-node partition health. Sum of per-rank owned DOFs across
    // ranks MUST equal the global unique-DOF count -- if it is LARGER, some nodes
    // are doubly-owned (counted on >1 rank), which double-counts them in the CG
    // inner products and corrupts the projection (multi-rank div != single-rank).
    {
        long long localOwned = s.numOwnedDofs;
        long long sumOwned = 0, maxOwned = 0;
        MPI_Allreduce(&localOwned, &sumOwned, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
        MPI_Allreduce(&localOwned, &maxOwned, 1, MPI_LONG_LONG, MPI_MAX, MPI_COMM_WORLD);
        if (s.rank == 0)
            std::cout << "  [owned-node check] sum(numOwnedDofs over ranks)=" << sumOwned
                      << "  (this should EQUAL the global unique node/DOF count; "
                      << "larger => doubly-owned boundary nodes)\n";
    }

    // FULL 27-NNZ sparsity (same pattern used by both matrices). Building once
    // means the velocity and pressure matrices share row/col/diag pointers.
    s.d_rowPtr.resize(s.numTotalDofs + 1);
    s.d_diagPtr.resize(s.numTotalDofs);
    if constexpr (std::is_same_v<ElementTag, HexTag>)
    {
        s.nnz = CvfemSparsityBuilder<KeyType>::buildFullSparsity(
            std::get<0>(d_conn).data(), std::get<1>(d_conn).data(), std::get<2>(d_conn).data(),
            std::get<3>(d_conn).data(), std::get<4>(d_conn).data(), std::get<5>(d_conn).data(),
            std::get<6>(d_conn).data(), std::get<7>(d_conn).data(), s.elementCount,
            s.d_node_to_dof.data(), s.numTotalDofs,
            s.d_rowPtr.data(), nullptr, nullptr, 0);
        s.d_colInd.resize(s.nnz);
        CvfemSparsityBuilder<KeyType>::buildFullSparsity(
            std::get<0>(d_conn).data(), std::get<1>(d_conn).data(), std::get<2>(d_conn).data(),
            std::get<3>(d_conn).data(), std::get<4>(d_conn).data(), std::get<5>(d_conn).data(),
            std::get<6>(d_conn).data(), std::get<7>(d_conn).data(), s.elementCount,
            s.d_node_to_dof.data(), s.numTotalDofs,
            s.d_rowPtr.data(), s.d_colInd.data(), s.d_diagPtr.data(), 0);
    }
    else
    {
        s.nnz = CvfemTetSparsityBuilder<KeyType>::buildFullSparsity(
            std::get<0>(d_conn).data(), std::get<1>(d_conn).data(),
            std::get<2>(d_conn).data(), std::get<3>(d_conn).data(), s.elementCount,
            s.d_node_to_dof.data(), s.numTotalDofs,
            s.d_rowPtr.data(), nullptr, nullptr, 0);
        s.d_colInd.resize(s.nnz);
        CvfemTetSparsityBuilder<KeyType>::buildFullSparsity(
            std::get<0>(d_conn).data(), std::get<1>(d_conn).data(),
            std::get<2>(d_conn).data(), std::get<3>(d_conn).data(), s.elementCount,
            s.d_node_to_dof.data(), s.numTotalDofs,
            s.d_rowPtr.data(), s.d_colInd.data(), s.d_diagPtr.data(), 0);
    }
    s.d_valuesVel.resize(s.nnz);
    s.d_valuesPre.resize(s.nnz);
    pt.lap("sparsity build");

    // Area vectors (single source of truth for face geometry across operators).
    s.d_areaVec_x.resize(s.elementCount * ElemTraits<ElementTag>::ScsPerElem);
    s.d_areaVec_y.resize(s.elementCount * ElemTraits<ElementTag>::ScsPerElem);
    s.d_areaVec_z.resize(s.elementCount * ElemTraits<ElementTag>::ScsPerElem);
    if constexpr (std::is_same_v<ElementTag, HexTag>)
    {
        precomputeAreaVectors<KeyType, RealType>(
            std::get<0>(d_conn).data(), std::get<1>(d_conn).data(), std::get<2>(d_conn).data(),
            std::get<3>(d_conn).data(), std::get<4>(d_conn).data(), std::get<5>(d_conn).data(),
            std::get<6>(d_conn).data(), std::get<7>(d_conn).data(), s.elementCount,
            d_x.data(), d_y.data(), d_z.data(),
            s.d_areaVec_x.data(), s.d_areaVec_y.data(), s.d_areaVec_z.data());
    }
    else
    {
        precomputeTetAreaVectors<KeyType, RealType>(
            std::get<0>(d_conn).data(), std::get<1>(d_conn).data(),
            std::get<2>(d_conn).data(), std::get<3>(d_conn).data(), s.elementCount,
            d_x.data(), d_y.data(), d_z.data(),
            s.d_areaVec_x.data(), s.d_areaVec_y.data(), s.d_areaVec_z.data());
    }
    pt.lap("area vectors");

    if (s.useFaceFlux)
    {
        if (s.useRhieChow || s.useVMSStab || s.useRcImplicit || s.useRcOnly || s.useRcBlend || s.useFemProjection
            || s.bcKind == NSStepper<KeyType, RealType, ElementTag>::BCKind::Periodic || s.outletBeta >= RealType(0))
        {
            if (s.rank == 0)
                std::cerr << "ERROR: --face-flux excludes the other Rhie-Chow, VMS and FEM projection options, periodic "
                             "boundaries and the outlet beta\n";
            MPI_Abort(MPI_COMM_WORLD, 1);
        }
        // Its Rhie-Chow bracket is the pressure stabilisation; PSPG would put tau L into K, which the
        // corrector's face form does not carry.
        if (s.usePSPG && s.rank == 0) std::cout << "face flux: PSPG off (the face flux carries the Rhie-Chow term)\n";
        s.usePSPG = false;
        faceFluxZero(s.d_faceFlux, s.elementCount * ElemTraits<ElementTag>::ScsPerElem);
        // G's weights: sum over the owned elements of each node's share, reverse-added.
        faceFluxZero(s.d_faceFluxGradW, s.nodeCount);
        cstone::DeviceVector<RealType> zx, zy, zz, zphi;
        faceFluxZero(zx, s.nodeCount);
        faceFluxZero(zy, s.nodeCount);
        faceFluxZero(zz, s.nodeCount);
        faceFluxZero(zphi, s.nodeCount);
        const auto c          = faceFluxConn(s);
        const size_t numLocal = s.domain.localElementCount();
        if (numLocal > 0)
        {
            faceFluxNodalGradientKernel<KeyType, RealType, ElementTag><<<int((numLocal + s.blockSize - 1) / s.blockSize), s.blockSize>>>(
                c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7], d_x.data(), d_y.data(), d_z.data(), zphi.data(), zx.data(),
                zy.data(), zz.data(), s.d_faceFluxGradW.data(), s.domain.startIndex(), numLocal);
            cudaDeviceSynchronize();
        }
        s.domain.reverseExchangeNodeHaloAdd(s.d_faceFluxGradW);
        if (s.rank == 0)
            std::cout << "face flux: the projection on a stored face flux (" << ElemTraits<ElementTag>::ScsPerElem
                      << " per element), Rhie-Chow scale " << s.faceFluxRcScale << " times (beta_L beta_R)^"
                      << s.faceFluxRcBetaPower
                      << (s.faceFluxRcSmoothMode == 1   ? ", smooth half without the fixed velocity components"
                          : s.faceFluxRcSmoothMode == 2 ? ", smooth half as u** carries it"
                                                        : "")
                      << "\n";
        pt.lap("face flux");
    }

    // PSPG (tau L added to the pressure operator) is implemented for tets only. With Hypre the
    // pressure operator is the compact CVFEM K, on which PSPG is inert (tau ~ h^2); the hex
    // runs without it.
    if (std::is_same_v<ElementTag, HexTag> && s.usePSPG && s.rank == 0)
        std::cerr << "NOTE: PSPG is implemented for tets only; the hex pressure operator is the CVFEM K\n";

    // Velocity matrix: nu * K assembled first (then we add M/dt and apply BC).
    s.laplacianVariant = kernelVariant;
    assembleLaplacian<KeyType, RealType, ElementTag>(s, s.d_node_to_dof, s.d_valuesVel, kernelVariant);
    // The Laplacian above was assembled with gamma=1 -> raw K. Scale by nu for
    // the diffusion matrix.
    {
        const RealType nuScale = nu;
        RealType* valPtr = s.d_valuesVel.data();
        thrust::for_each(thrust::device,
                          thrust::counting_iterator<int>(0),
                          thrust::counting_iterator<int>(s.nnz),
                          [valPtr, nuScale] __device__ (int k) { valPtr[k] *= nuScale; });
        cudaDeviceSynchronize();
    }
    pt.lap("assembly nu*K (velocity)");

    // Cross-rank periodic seam: ship rank A's slave-row stiffness to the
    // master-owner rank and accumulate into the master row. cstone delivers
    // the periodic-image elements as halos, but the assembler's ownership
    // gate skips them on the master-owner rank (the slave-image node is a
    // ghost there). Without this MPI exchange the master row is missing
    // ~70% of its off-diagonal stiffness. One-shot at setup. No-op when
    // numRanks==1 or no cross-rank peers exist.
    // Pressure matrix: same K (no nu scale). Assemble into d_valuesPre.
    assembleLaplacian<KeyType, RealType, ElementTag>(s, s.d_node_to_dof, s.d_valuesPre, kernelVariant);
    if (s.outletBeta >= RealType(0))
    {
        s.d_outlet_pressure_base.resize(s.nnz);
        thrust::copy(thrust::device, thrust::device_pointer_cast(s.d_valuesPre.data()), thrust::device_pointer_cast(s.d_valuesPre.data() + s.d_valuesPre.size()),
                     thrust::device_pointer_cast(s.d_outlet_pressure_base.data()));
    }
    pt.lap("assembly K (pressure)");

    // Lumped mass (per-node + reverse-halo). Identical to B.2/B.3/B.4 pattern.
    s.d_mass.resize(s.numOwnedDofs);
    thrust::fill(thrust::device_pointer_cast(s.d_mass.data()),
                 thrust::device_pointer_cast(s.d_mass.data() + s.numOwnedDofs),
                 RealType(0));
    // Persistent per-NODE lumped mass with halo-exchanged ghost values.
    // Needed by the assembled-DDT preconditioner builder so face entries
    // touching a ghost endpoint use the correct V_ghost (which lives on
    // another rank). Without this, every assembled row that has a ghost
    // neighbor is systematically wrong (entry magnitude ~halved), AMG sees
    // an unbalanced operator, and DDT+Hypre diverges on cube16 step 1.
    // Hexes: refuse an inverted or degenerate element before the lumped mass and the convection
    // kernel would leave it out (validateHexGeometry).
    validateHexGeometry(s);
    s.d_massNode.resize(s.nodeCount);
    thrust::fill(thrust::device_pointer_cast(s.d_massNode.data()),
                 thrust::device_pointer_cast(s.d_massNode.data() + s.nodeCount),
                 RealType(0));
    {
        // OWNED-only per-element scatter + reverseExchangeNodeHaloAdd: standard
        // pattern for cross-rank shared-FACE nodes. Periodic-pair cross-rank
        // contributions are NOT routed this way (slave/master have distinct
        // SFC keys, see domain.hpp comment around line 1607) -- a separate
        // periodic-pair MPI exchange runs below.
        size_t startElem = s.domain.startIndex();
        size_t numLocal  = s.domain.localElementCount();
        if (numLocal > 0)
        {
            int eBlocks = int((numLocal + s.blockSize - 1) / s.blockSize);
            auto cp = connPtrs<ElementTag, KeyType>(d_conn);
            if constexpr (std::is_same_v<ElementTag, HexTag>)
                computeLumpedMassPerNodeKernel<KeyType, RealType, ElementTag><<<eBlocks, s.blockSize>>>(
                    cp[0], cp[1], cp[2], cp[3], cp[4], cp[5], cp[6], cp[7],
                    d_x.data(), d_y.data(), d_z.data(),
                    s.d_massNode.data(), startElem, numLocal);
            else
                computeLumpedMassPerNodeKernel<KeyType, RealType, ElementTag><<<eBlocks, s.blockSize>>>(
                    cp[0], cp[1], cp[2], cp[3], nullptr, nullptr, nullptr, nullptr,
                    d_x.data(), d_y.data(), d_z.data(),
                    s.d_massNode.data(), startElem, numLocal);
            cudaDeviceSynchronize();
        }
        s.domain.reverseExchangeNodeHaloAdd(s.d_massNode);
        maybePeriodicSum<KeyType, RealType, ElementTag>(s, s.d_massNode);
        // Identity-safe sliver fix: floor the lumped mass M_i up to a small
        // fraction of the max so a degenerate sliver cell (tiny V_i -> huge 1/V_i)
        // cannot blow up grad(p)/the DDT diagonal. Because A = D M^-1 D^T and the
        // CORRECTOR also applies M^-1 from this SAME d_massNode, flooring the mass
        // changes operator AND corrector by the same M^-1 -> div(u^{n+1})=0 is
        // PRESERVED (unlike an operator-diagonal floor, which only the operator
        // sees -> leaves an un-projected divergence residual -> smooth blowup).
        // Done on the halo-exchanged mass BEFORE the DDT diagonal cache + corrector
        // read it. Env MARS_MASS_FLOOR_FRAC (default 1e-3*max; 0 disables).
        {
            RealType locMax = mars::reduce(thrust::device_pointer_cast(s.d_massNode.data()),
                thrust::device_pointer_cast(s.d_massNode.data() + s.nodeCount),
                RealType(0), thrust::maximum<RealType>());
            RealType gMax = locMax;
            if (s.numRanks > 1) {
                MPI_Datatype mr = std::is_same<RealType,double>::value ? MPI_DOUBLE : MPI_FLOAT;
                MPI_Allreduce(&locMax, &gMax, 1, mr, MPI_MAX, MPI_COMM_WORLD);
            }
            RealType mfrac = RealType(1e-3);
            const char* evM = std::getenv("MARS_MASS_FLOOR_FRAC");
            if (evM) { double v = std::atof(evM); if (v >= 0) mfrac = RealType(v); }
            RealType mFloor = mfrac * gMax;
            if (mFloor > RealType(0)) {
                thrust::transform(thrust::device,
                    thrust::device_pointer_cast(s.d_massNode.data()),
                    thrust::device_pointer_cast(s.d_massNode.data() + s.nodeCount),
                    thrust::device_pointer_cast(s.d_massNode.data()),
                    [mFloor] __device__ (RealType m) { return m < mFloor ? mFloor : m; });
                if (s.rank == 0)
                    std::cout << "  [mass-floor] M_i floored to " << std::scientific << mFloor
                              << " (= " << mfrac << " * max_mass; identity-safe sliver fix)"
                              << std::defaultfloat << "\n";
            }
        }

        // Forward halo: ghost slots get owner-rank V values so DDT assembler
        // can read s.d_massNode[ghostNode] and get the correct V.
        s.domain.exchangeNodeHalo(s.d_massNode);
        int nBlocks = (s.nodeCount + s.blockSize - 1) / s.blockSize;
        gatherOwnedNodeMassToDofKernel<RealType><<<nBlocks, s.blockSize>>>(
            s.d_massNode.data(),
            s.d_node_to_dof.data(), d_nodeOwnership.data(),
            s.d_mass.data(), s.nodeCount, s.numOwnedDofs);
        cudaDeviceSynchronize();

        // DIAGNOSTIC: total control volume = sum of OWNED-node lumped mass over
        // ALL ranks. This MUST equal the single-rank total (the domain volume) --
        // it is rank-count-invariant. If multi-rank sum < single-rank, boundary
        // nodes are MISSING off-rank element volume => their 1/V_i is too large
        // => grad(p) and the corrector blow up there (seen as |gP|max ~ 1e4).
        {
            const uint8_t* ownPtr = d_nodeOwnership.data();
            const RealType* mP    = s.d_massNode.data();
            double localMass = mars::transformReduce(thrust::counting_iterator<size_t>(0),
                thrust::counting_iterator<size_t>(s.nodeCount),
                [ownPtr, mP] __device__ (size_t i) -> double {
                    return (ownPtr[i] == 1) ? double(mP[i]) : 0.0;
                }, 0.0, thrust::plus<double>());
            double globalMass = 0;
            MPI_Allreduce(&localMass, &globalMass, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
            if (s.rank == 0)
                std::cout << "  [mass-sum check] sum(owned d_massNode over ranks)=" << std::scientific
                          << std::setprecision(8) << globalMass << std::defaultfloat
                          << "  (rank-count-INVARIANT = domain volume; if 4-rank < 1-rank, "
                          << "boundary nodes miss off-rank volume)\n";
        }
    }
    pt.lap("lumped mass");

    // Optional: print min/max/mean of d_mass + count of slots at "full" mass
    // (= V_e for the unit-mesh cube16 case) vs "half" mass. Distinguishes
    // periodic-pair sums "actually happening" from "missing".
    if (std::getenv("MARS_PERIODIC_HALO_DBG") != nullptr)
    {
        thrust::host_vector<RealType> h_mass(s.numOwnedDofs);
        thrust::copy(thrust::device_pointer_cast(s.d_mass.data()),
                     thrust::device_pointer_cast(s.d_mass.data() + s.numOwnedDofs),
                     h_mass.begin());
        double lmin = 1e30, lmax = -1e30, lsum = 0.0;
        for (size_t i = 0; i < h_mass.size(); ++i) {
            double v = double(h_mass[i]);
            if (v < lmin) lmin = v;
            if (v > lmax) lmax = v;
            lsum += v;
        }
        double gmin, gmax, gsum;
        long long lcount = (long long)h_mass.size(), gcount = 0;
        MPI_Reduce(&lmin, &gmin, 1, MPI_DOUBLE, MPI_MIN, 0, MPI_COMM_WORLD);
        MPI_Reduce(&lmax, &gmax, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
        MPI_Reduce(&lsum, &gsum, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
        MPI_Reduce(&lcount, &gcount, 1, MPI_LONG_LONG, MPI_SUM, 0, MPI_COMM_WORLD);
        if (s.rank == 0) {
            std::cout << "[DBG mass] global owned-DOF count=" << gcount
                      << std::scientific << std::setprecision(6)
                      << " min=" << gmin
                      << " max=" << gmax
                      << " sum=" << gsum
                      << std::defaultfloat
                      << " (expected for cube16/unit-box: sum=1.0; full V_e ~ 2.44e-4; half V_e ~ 1.22e-4)\n";
        }
    }

    // Assemble the matrix-free DDT operator into a CSR matrix with the
    // DEDICATED two-hop-through-shared-node sparsity. The operator
    // A = D M^-1 D^T couples pairs (r,c) of nodes that share ANY face-endpoint
    // i, INCLUDING the case where r and c live in different hex elements
    // that share only the corner i. buildFullSparsity only emits intra-element
    // pairs, so cross-element pairs that the assembler kernel writes get
    // silently dropped by atomicAddSparseEntry's binary search. The dedicated
    // buildDDTSparsity uses the same node->element CSR the assembler uses
    // and emits exactly the pairs the assembler writes; verified bit-exact
    // against applyDDTPerNode via MARS_DDT_PROBE_DIFF=1.
    //
    // Hex branch: buildDDTSparsity / assembleDDTPerNodeKernel spell std::get<7>
    // and the fixed hex 8-corner / nodeFaces[8][3] incidence. The TET branch
    // (else if constexpr below) is the parallel path: buildDDTSparsityTet /
    // assembleDDTPerNodeKernelTet with the 4-corner / nodeFaces[4][3] / 6-SCS
    // incidence. if constexpr keeps each block's std::get<>/table out of the
    // other element's compile. Both produce the same assembled A = D M^-1 D^T;
    // the matrix-free applyDDTPerNode path is independent and untouched.
    if constexpr (std::is_same_v<ElementTag, HexTag>)
    {
    const auto& d_n2eOff_sparsity  = s.domain.getNodeToElementOffsets();
    const auto& d_n2eList_sparsity = s.domain.getNodeToElementList();
    s.d_rowPtrDDT.resize(s.numTotalDofs + 1);
    s.d_diagPtrDDT.resize(s.numTotalDofs);
    s.nnzDDT = CvfemSparsityBuilder<KeyType>::buildDDTSparsity(
        std::get<0>(d_conn).data(), std::get<1>(d_conn).data(), std::get<2>(d_conn).data(),
        std::get<3>(d_conn).data(), std::get<4>(d_conn).data(), std::get<5>(d_conn).data(),
        std::get<6>(d_conn).data(), std::get<7>(d_conn).data(),
        s.elementCount, s.nodeCount,
        d_n2eOff_sparsity.data(), d_n2eList_sparsity.data(),
        s.d_node_to_dof.data(), s.numTotalDofs,
        s.d_rowPtrDDT.data(), nullptr, nullptr, 0);
    s.d_colIndDDT.resize(s.nnzDDT);
    CvfemSparsityBuilder<KeyType>::buildDDTSparsity(
        std::get<0>(d_conn).data(), std::get<1>(d_conn).data(), std::get<2>(d_conn).data(),
        std::get<3>(d_conn).data(), std::get<4>(d_conn).data(), std::get<5>(d_conn).data(),
        std::get<6>(d_conn).data(), std::get<7>(d_conn).data(),
        s.elementCount, s.nodeCount,
        d_n2eOff_sparsity.data(), d_n2eList_sparsity.data(),
        s.d_node_to_dof.data(), s.numTotalDofs,
        s.d_rowPtrDDT.data(), s.d_colIndDDT.data(), s.d_diagPtrDDT.data(), 0);
    s.d_valuesDDT.resize(s.nnzDDT);
    thrust::fill(thrust::device_pointer_cast(s.d_valuesDDT.data()),
                 thrust::device_pointer_cast(s.d_valuesDDT.data() + s.nnzDDT),
                 RealType(0));
    {
        // Node-driven assembly: one thread per OWNED node i, gather all
        // SCS faces incident to i via the node->element CSR (which spans
        // local + halo elements), enumerate all face pairs (g, f), and
        // contribute analytically. Captures cross-element face pairs that
        // a per-element kernel would miss because of the per-node M^-1
        // step in applyDDTPerNode (root cause documented above the kernel).
        const auto& d_n2eOff  = s.domain.getNodeToElementOffsets();
        const auto& d_n2eList = s.domain.getNodeToElementList();
        if (s.nodeCount > 0)
        {
            cstone::DeviceVector<int> d_overflow(1, 0);
            int nBlocks = int((s.nodeCount + s.blockSize - 1) / s.blockSize);
            assembleDDTPerNodeKernel<KeyType, RealType><<<nBlocks, s.blockSize>>>(
                std::get<0>(d_conn).data(), std::get<1>(d_conn).data(),
                std::get<2>(d_conn).data(), std::get<3>(d_conn).data(),
                std::get<4>(d_conn).data(), std::get<5>(d_conn).data(),
                std::get<6>(d_conn).data(), std::get<7>(d_conn).data(),
                s.d_areaVec_x.data(), s.d_areaVec_y.data(), s.d_areaVec_z.data(),
                d_n2eOff.data(), d_n2eList.data(),
                s.d_node_to_dof.data(), d_nodeOwnership.data(),
                s.d_massNode.data(),
                s.d_rowPtrDDT.data(), s.d_colIndDDT.data(), s.numOwnedDofs,
                s.d_valuesDDT.data(), s.nodeCount, d_overflow.data());
            cudaDeviceSynchronize();
            int overflow = 0;
            cudaMemcpy(&overflow, d_overflow.data(), sizeof(int), cudaMemcpyDeviceToHost);
            if (overflow > 0)
            {
                std::cerr << "ERROR: rank " << s.rank << ": " << overflow
                          << " nodes have more SCS faces than the hex D M^-1 D^T assembly holds ("
                          << ElemTraits<HexTag>::MaxFacesPerNode << ", mars_element_traits.hpp)\n";
                MPI_Abort(MPI_COMM_WORLD, 1);
            }
        }
        // Post-assembly health check: every owned row must have a non-zero
        // diagonal entry (Hypre BoomerAMG strength-of-connection asserts on
        // |A[i,i]| > 0; missing or zero diag is a documented cause of
        // HYPRE_ERROR_GENERIC on setup). Run on rank 0 only since this is
        // a structural property -- all ranks should see the same answer for
        // their own owned rows. (Print only if a defect is found.)
        if (s.rank == 0)
        {
            std::vector<int> hRowPtr(s.numOwnedDofs + 1);
            cudaMemcpy(hRowPtr.data(), s.d_rowPtrDDT.data(),
                       (s.numOwnedDofs + 1) * sizeof(int), cudaMemcpyDeviceToHost);
            std::vector<int> hColInd(hRowPtr[s.numOwnedDofs]);
            std::vector<RealType> hVals(hRowPtr[s.numOwnedDofs]);
            cudaMemcpy(hColInd.data(), s.d_colIndDDT.data(),
                       hRowPtr[s.numOwnedDofs] * sizeof(int), cudaMemcpyDeviceToHost);
            cudaMemcpy(hVals.data(), s.d_valuesDDT.data(),
                       hRowPtr[s.numOwnedDofs] * sizeof(RealType), cudaMemcpyDeviceToHost);
            int emptyRows = 0, missingDiag = 0, zeroDiag = 0, negDiag = 0;
            int firstEmpty = -1, firstMissingDiag = -1;
            RealType minDiag = 1e30, maxDiag = -1e30;
            for (int r = 0; r < s.numOwnedDofs; ++r)
            {
                int rs = hRowPtr[r], re = hRowPtr[r + 1];
                if (re == rs) { emptyRows++; if (firstEmpty<0) firstEmpty=r; continue; }
                int diagIdx = -1;
                for (int k = rs; k < re; ++k) if (hColInd[k] == r) { diagIdx = k; break; }
                if (diagIdx < 0) {
                    missingDiag++;
                    if (firstMissingDiag<0) firstMissingDiag=r;
                    continue;
                }
                RealType d = hVals[diagIdx];
                if (d == RealType(0)) zeroDiag++;
                else if (d < RealType(0)) negDiag++;
                if (d < minDiag) minDiag = d;
                if (d > maxDiag) maxDiag = d;
            }
            std::cout << "  [DDT-health] emptyRows=" << emptyRows
                      << " missingDiag=" << missingDiag
                      << " zeroDiag=" << zeroDiag
                      << " negDiag=" << negDiag
                      << " diag range=[" << minDiag << ", " << maxDiag << "]\n";
            if (emptyRows > 0)
                std::cout << "    first empty row: " << firstEmpty << "\n";
            if (missingDiag > 0)
                std::cout << "    first missing-diag row: " << firstMissingDiag << "\n";
        }
    }
    pt.lap("assembly D M^-1 D^T (node-driven, 27-NNZ)");

    // Optional diagonal shift on the DDT matrix: A := A + eps * I. Hypre PCG
    // strictly requires SPD. D M^-1 D^T is SPSD (constant mode in nullspace);
    // even with the pin BC, near-null modes survive in finite precision and
    // trigger PCG's pAp <= 0 check, returning error 1. A small diagonal shift
    // breaks the null mode (operator becomes A + eps*I with smallest eigenvalue
    // >= eps > 0) at the cost of perturbing the projection slightly. Default
    // 0 (no shift); set env MARS_DDT_DIAG_SHIFT=1e-10 to enable.
    {
        const char* shiftEnv = std::getenv("MARS_DDT_DIAG_SHIFT");
        RealType eps = (shiftEnv) ? RealType(std::atof(shiftEnv)) : RealType(0);
        if (eps > RealType(0))
        {
            int dofBlocks = (s.numOwnedDofs + s.blockSize - 1) / s.blockSize;
            const int* dpDdt = s.d_diagPtrDDT.data();
            RealType* vDdt   = s.d_valuesDDT.data();
            int n            = s.numOwnedDofs;
            thrust::for_each(thrust::device,
                thrust::counting_iterator<int>(0),
                thrust::counting_iterator<int>(n),
                [dpDdt, vDdt, eps] __device__ (int r) {
                    vDdt[dpDdt[r]] += eps;
                });
            cudaDeviceSynchronize();
            if (s.rank == 0)
                std::cout << "  [DDT] diagonal shift A := A + "
                          << std::scientific << eps << " * I (Hypre SPD regularization)\n"
                          << std::defaultfloat;
        }
    }
    } // end if constexpr hex (DDT operator block)

    // Tet DDT operator: same assembled A = D M^-1 D^T path as hex above, but
    // tet has 4 corners / 6 SCS edges so it goes through buildDDTSparsityTet
    // (4 conn columns, nodeFaces[4][3]) and assembleDDTPerNodeKernelTet. The
    // matrix-free applyDDTPerNode (the path the user keeps) is UNCHANGED; this
    // is the additive assembled path for Hypre. Bit-exactness against the
    // matrix-free operator is checked via MARS_DDT_PROBE_DIFF (tet branch below).
    // NOTE: when PSPG is on (s.usePSPG), applyDDTPerNode also adds tau*L; that
    // term is NOT in this assembled A, so the probe must run with PSPG off to
    // see a clean match (documented at the probe).
    else if constexpr (std::is_same_v<ElementTag, TetTag>)
    {
    const auto& d_n2eOff_sparsity  = s.domain.getNodeToElementOffsets();
    const auto& d_n2eList_sparsity = s.domain.getNodeToElementList();
    s.d_rowPtrDDT.resize(s.numTotalDofs + 1);
    s.d_diagPtrDDT.resize(s.numTotalDofs);
    s.nnzDDT = CvfemSparsityBuilder<KeyType>::buildDDTSparsityTet(
        std::get<0>(d_conn).data(), std::get<1>(d_conn).data(),
        std::get<2>(d_conn).data(), std::get<3>(d_conn).data(),
        s.elementCount, s.nodeCount,
        d_n2eOff_sparsity.data(), d_n2eList_sparsity.data(),
        s.d_node_to_dof.data(), s.numTotalDofs,
        s.d_rowPtrDDT.data(), nullptr, nullptr, 0);
    s.d_colIndDDT.resize(s.nnzDDT);
    CvfemSparsityBuilder<KeyType>::buildDDTSparsityTet(
        std::get<0>(d_conn).data(), std::get<1>(d_conn).data(),
        std::get<2>(d_conn).data(), std::get<3>(d_conn).data(),
        s.elementCount, s.nodeCount,
        d_n2eOff_sparsity.data(), d_n2eList_sparsity.data(),
        s.d_node_to_dof.data(), s.numTotalDofs,
        s.d_rowPtrDDT.data(), s.d_colIndDDT.data(), s.d_diagPtrDDT.data(), 0);
    s.d_valuesDDT.resize(s.nnzDDT);
    thrust::fill(thrust::device_pointer_cast(s.d_valuesDDT.data()),
                 thrust::device_pointer_cast(s.d_valuesDDT.data() + s.nnzDDT),
                 RealType(0));
    {
        const auto& d_n2eOff  = s.domain.getNodeToElementOffsets();
        const auto& d_n2eList = s.domain.getNodeToElementList();
        if (s.nodeCount > 0)
        {
            int nBlocks = int((s.nodeCount + s.blockSize - 1) / s.blockSize);
            assembleDDTPerNodeKernelTet<KeyType, RealType><<<nBlocks, s.blockSize>>>(
                std::get<0>(d_conn).data(), std::get<1>(d_conn).data(),
                std::get<2>(d_conn).data(), std::get<3>(d_conn).data(),
                s.d_areaVec_x.data(), s.d_areaVec_y.data(), s.d_areaVec_z.data(),
                d_n2eOff.data(), d_n2eList.data(),
                s.d_node_to_dof.data(), d_nodeOwnership.data(),
                s.d_massNode.data(),
                s.d_rowPtrDDT.data(), s.d_colIndDDT.data(), s.numOwnedDofs,
                s.d_valuesDDT.data(), s.nodeCount);
            cudaDeviceSynchronize();
        }

        // --rc-blend: the Rhie-Chow operator, as OpenAccel has it.
        //
        //     A = (1-c)*K + c*A_gram        c = (rho/dtEff)*D = (2/3)*relaxU
        //
        // Rhie-Chow is D*(G - grad_e p): G is the projected NODAL gradient, whose divergence is
        // A_gram = D M^-1 D^T, and grad_e is the ELEMENT gradient, whose divergence is K. So the
        // stabilization is the DIFFERENCE of the two Laplacians, and the operator is a blend of
        // them -- not K plus something, which is what the earlier --rc-implicit got wrong by
        // implicitizing only the grad_e half and landing back on a multiple of K.
        //
        // Verified in scripts/rc_algebra_check.py on random tets: K - A_gram is NOT a scalar
        // multiple of K (52-94% survives removing the best-fit multiple), it is symmetric to
        // machine precision, and its row sums vanish. The stabilizing direction is A_gram - K
        // (eigenvalues of K - A_gram are all <= 0), which is what this blend produces for c > 0.
        //
        // c is a SCALAR on purpose. A per-node c breaks the null space: sum_j (1-c_ij)K_ij is not
        // zero once c varies, so constants stop being annihilated and the pin no longer removes a
        // genuine null mode. And it would gain nothing -- a_P is mass-dominated by ~5000x, so
        // (rho/dtEff)*D is already the constant (2/3)*relaxU everywhere except the Dirichlet rows,
        // which get overwritten anyway.
        if (s.useRcBlend && s.nnzDDT > 0)
        {
            const RealType c = (s.rcBlend > RealType(0)) ? s.rcBlend
                                                         : (RealType(2) / RealType(3)) * s.relaxU;
            thrust::transform(thrust::device,
                              thrust::device_pointer_cast(s.d_valuesDDT.data()),
                              thrust::device_pointer_cast(s.d_valuesDDT.data() + s.nnzDDT),
                              thrust::device_pointer_cast(s.d_valuesDDT.data()),
                              [c] __device__(RealType v) { return c * v; });
            cudaDeviceSynchronize();
            const int eB = int((s.elementCount + s.blockSize - 1) / s.blockSize);
            assembleScaledStiffnessIntoDDTKernel<KeyType, RealType><<<eB, s.blockSize>>>(
                std::get<0>(d_conn).data(), std::get<1>(d_conn).data(),
                std::get<2>(d_conn).data(), std::get<3>(d_conn).data(),
                s.domain.getNodeX().data(), s.domain.getNodeY().data(), s.domain.getNodeZ().data(),
                RealType(1) - c,
                s.d_node_to_dof.data(), d_nodeOwnership.data(),
                s.d_rowPtrDDT.data(), s.d_colIndDDT.data(), s.numOwnedDofs,
                s.d_valuesDDT.data(), s.elementCount);
            cudaDeviceSynchronize();
            if (s.rank == 0)
                std::cout << "  [rc-blend] pressure operator = (1-c)*K + c*A_gram, c=" << c
                          << " -- the Rhie-Chow difference, assembled in the DDT pattern because"
                          << " A_gram is wider than K\n";
        }

        // Same post-assembly health check as the hex branch (rank 0 only).
        if (s.rank == 0)
        {
            std::vector<int> hRowPtr(s.numOwnedDofs + 1);
            cudaMemcpy(hRowPtr.data(), s.d_rowPtrDDT.data(),
                       (s.numOwnedDofs + 1) * sizeof(int), cudaMemcpyDeviceToHost);
            std::vector<int> hColInd(hRowPtr[s.numOwnedDofs]);
            std::vector<RealType> hVals(hRowPtr[s.numOwnedDofs]);
            cudaMemcpy(hColInd.data(), s.d_colIndDDT.data(),
                       hRowPtr[s.numOwnedDofs] * sizeof(int), cudaMemcpyDeviceToHost);
            cudaMemcpy(hVals.data(), s.d_valuesDDT.data(),
                       hRowPtr[s.numOwnedDofs] * sizeof(RealType), cudaMemcpyDeviceToHost);
            int emptyRows = 0, missingDiag = 0, zeroDiag = 0, negDiag = 0;
            int firstEmpty = -1, firstMissingDiag = -1;
            RealType minDiag = 1e30, maxDiag = -1e30;
            for (int r = 0; r < s.numOwnedDofs; ++r)
            {
                int rs = hRowPtr[r], re = hRowPtr[r + 1];
                if (re == rs) { emptyRows++; if (firstEmpty<0) firstEmpty=r; continue; }
                int diagIdx = -1;
                for (int k = rs; k < re; ++k) if (hColInd[k] == r) { diagIdx = k; break; }
                if (diagIdx < 0) {
                    missingDiag++;
                    if (firstMissingDiag<0) firstMissingDiag=r;
                    continue;
                }
                RealType d = hVals[diagIdx];
                if (d == RealType(0)) zeroDiag++;
                else if (d < RealType(0)) negDiag++;
                if (d < minDiag) minDiag = d;
                if (d > maxDiag) maxDiag = d;
            }
            std::cout << "  [DDT-health] emptyRows=" << emptyRows
                      << " missingDiag=" << missingDiag
                      << " zeroDiag=" << zeroDiag
                      << " negDiag=" << negDiag
                      << " diag range=[" << minDiag << ", " << maxDiag << "]\n";
            if (emptyRows > 0)
                std::cout << "    first empty row: " << firstEmpty << "\n";
            if (missingDiag > 0)
                std::cout << "    first missing-diag row: " << firstMissingDiag << "\n";
        }
    }
    pt.lap("assembly D M^-1 D^T (tet, node-driven)");

    // Assemble PSPG tau*L into the SAME CSR (when usePSPG). Keeps the
    // stabilization on the assembled/Hypre path (the matrix-free PSPG inside
    // applyDDTPerNode is bypassed when we solve the assembled operator), AND
    // regularizes the spectrum toward diagonal dominance so Jacobi/BoomerAMG
    // can precondition the otherwise 9-OOM-spread Gram-form operator.
    if (s.usePSPG && s.elementCount > 0)
    {
        RealType tauL = (s.pspgTau > RealType(0)) ? s.pspgTau : s.pspgTauAuto;
        if (tauL > RealType(0))
        {
            int eB = int((s.elementCount + s.blockSize - 1) / s.blockSize);
            assemblePSPGStiffnessTetKernel<KeyType, RealType><<<eB, s.blockSize>>>(
                std::get<0>(d_conn).data(), std::get<1>(d_conn).data(),
                std::get<2>(d_conn).data(), std::get<3>(d_conn).data(),
                s.domain.getNodeX().data(), s.domain.getNodeY().data(), s.domain.getNodeZ().data(),
                s.d_node_to_dof.data(), d_nodeOwnership.data(),
                s.d_rowPtrDDT.data(), s.d_colIndDDT.data(), s.numOwnedDofs,
                tauL, s.d_valuesDDT.data(), s.elementCount);
            cudaDeviceSynchronize();
            if (s.rank == 0)
                std::cout << "  [DDT] assembled PSPG tau*L into CSR (tau=" << std::scientific
                          << tauL << ")" << std::defaultfloat << "\n";
        }
    }

    // Same optional diagonal shift A := A + eps*I (MARS_DDT_DIAG_SHIFT) as hex.
    {
        const char* shiftEnv = std::getenv("MARS_DDT_DIAG_SHIFT");
        RealType eps = (shiftEnv) ? RealType(std::atof(shiftEnv)) : RealType(0);
        if (eps > RealType(0))
        {
            int n = s.numOwnedDofs;
            const int* dpDdt = s.d_diagPtrDDT.data();
            RealType* vDdt   = s.d_valuesDDT.data();
            thrust::for_each(thrust::device,
                thrust::counting_iterator<int>(0),
                thrust::counting_iterator<int>(n),
                [dpDdt, vDdt, eps] __device__ (int r) {
                    vDdt[dpDdt[r]] += eps;
                });
            cudaDeviceSynchronize();
            if (s.rank == 0)
                std::cout << "  [DDT] diagonal shift A := A + "
                          << std::scientific << eps << " * I (Hypre SPD regularization)\n"
                          << std::defaultfloat;
        }
    }

    // Assemble the EXACT conjugate operator A_fem = D_fem M^-1 D_fem^T for the
    // --pressure-k FEM projection (gated on useFemProjection). The FEM Gram
    // couples (a,b) iff both lie in some node i's 1-ring -- the SAME two-hop
    // pattern as the DDT sparsity (every other tet corner is an SCS-edge
    // neighbour of i), so we reuse buildDDTSparsityTet here; only the per-element
    // stencil differs (-(V/4)dNdx_i, 4 per element, vs the 6 SCS area-vectors).
    //
    // The exact-Gram operator A_fem = D_fem M^-1 D_fem^T is the conjugate of the
    // FEM corrector gradient, so solving it gives machine-exact div=0 -- BUT it
    // is a dense non-M-matrix Gram product that BoomerAMG cannot coarsen on a
    // non-uniform mesh (grid complexity ~1.05, erratic V-cycle). The DEFAULT
    // --pressure-k path solves the AMG-friendly Galerkin K (s.Apre) and corrects
    // with the SAME FEM weak gradient (gated on useFemProjection alone, below):
    // K is spectrally equivalent to A_fem, so the corrector contracts divergence
    // to a small bounded residual that PSPG/PISO absorb -- the standard collocated
    // method. Assemble A_fem ONLY when explicitly opted in (MARS_FEMGRAM_SOLVE);
    // otherwise nnzFemGram stays 0 -> pressureMat=K, no Jacobi scaling.
    if (s.useFemProjection && std::getenv("MARS_FEMGRAM_SOLVE") != nullptr)
    {
        s.d_rowPtrFemGram.resize(s.numTotalDofs + 1);
        s.d_diagPtrFemGram.resize(s.numTotalDofs);
        s.nnzFemGram = CvfemSparsityBuilder<KeyType>::buildDDTSparsityTet(
            std::get<0>(d_conn).data(), std::get<1>(d_conn).data(),
            std::get<2>(d_conn).data(), std::get<3>(d_conn).data(),
            s.elementCount, s.nodeCount,
            d_n2eOff_sparsity.data(), d_n2eList_sparsity.data(),
            s.d_node_to_dof.data(), s.numTotalDofs,
            s.d_rowPtrFemGram.data(), nullptr, nullptr, 0);
        s.d_colIndFemGram.resize(s.nnzFemGram);
        CvfemSparsityBuilder<KeyType>::buildDDTSparsityTet(
            std::get<0>(d_conn).data(), std::get<1>(d_conn).data(),
            std::get<2>(d_conn).data(), std::get<3>(d_conn).data(),
            s.elementCount, s.nodeCount,
            d_n2eOff_sparsity.data(), d_n2eList_sparsity.data(),
            s.d_node_to_dof.data(), s.numTotalDofs,
            s.d_rowPtrFemGram.data(), s.d_colIndFemGram.data(),
            s.d_diagPtrFemGram.data(), 0);
        s.d_valuesFemGram.resize(s.nnzFemGram);
        thrust::fill(thrust::device_pointer_cast(s.d_valuesFemGram.data()),
                     thrust::device_pointer_cast(s.d_valuesFemGram.data() + s.nnzFemGram),
                     RealType(0));
        if (s.nodeCount > 0)
        {
            int nBlocks = int((s.nodeCount + s.blockSize - 1) / s.blockSize);
            assembleFemGramPerNodeKernelTet<KeyType, RealType><<<nBlocks, s.blockSize>>>(
                std::get<0>(d_conn).data(), std::get<1>(d_conn).data(),
                std::get<2>(d_conn).data(), std::get<3>(d_conn).data(),
                s.domain.getNodeX().data(), s.domain.getNodeY().data(), s.domain.getNodeZ().data(),
                d_n2eOff_sparsity.data(), d_n2eList_sparsity.data(),
                s.d_node_to_dof.data(), d_nodeOwnership.data(),
                s.d_massNode.data(),
                s.d_rowPtrFemGram.data(), s.d_colIndFemGram.data(), s.numOwnedDofs,
                s.d_valuesFemGram.data(), s.nodeCount);
            cudaDeviceSynchronize();
        }
        // Health check (rank 0): A_fem = D_gal M^-1 D_gal^T is an SPD Laplacian-
        // like Gram form. Its ABSOLUTE diagonal is O(h) (the Gram form scales as
        // h^{d-2}=h^1 in 3D: g_a=V dNdx~h^2, g_a^2/M~h^4/h^3=h), SAME scale as
        // the Galerkin K (V dNdx.dNdx~h). So on a fine mesh a diag of ~1e-2 is
        // CORRECT, not near-zero -- the verified-zero SCS-DDT artifact is a
        // RELATIVE collapse (diag << offdiag), which this check separates out.
        // The real health signals are SCALE-FREE:
        //   (1) diag > 0 everywhere (SPD), no empty/missing-diag rows;
        //   (2) row-sum ~ 0 (constant null mode -> pure-Neumann Laplacian);
        //   (3) diag-dominance ratio rho = diag / sum|offdiag| ~ 1 for interior
        //       rows (the closed-1-ring self-term cancels, neighbours don't, so
        //       diag = -sum offdiag exactly; a COLLAPSED diag gives rho << 1).
        if (s.rank == 0)
        {
            std::vector<int> hRowPtr(s.numOwnedDofs + 1);
            cudaMemcpy(hRowPtr.data(), s.d_rowPtrFemGram.data(),
                       (s.numOwnedDofs + 1) * sizeof(int), cudaMemcpyDeviceToHost);
            std::vector<int> hColInd(hRowPtr[s.numOwnedDofs]);
            std::vector<RealType> hVals(hRowPtr[s.numOwnedDofs]);
            cudaMemcpy(hColInd.data(), s.d_colIndFemGram.data(),
                       hRowPtr[s.numOwnedDofs] * sizeof(int), cudaMemcpyDeviceToHost);
            cudaMemcpy(hVals.data(), s.d_valuesFemGram.data(),
                       hRowPtr[s.numOwnedDofs] * sizeof(RealType), cudaMemcpyDeviceToHost);
            int emptyRows = 0, missingDiag = 0, zeroDiag = 0, negDiag = 0;
            RealType minDiag = 1e30, maxDiag = -1e30;
            // Scale-free worst case: the SMALLEST diag/sum|offdiag| over interior
            // rows. A collapsed (SCS-DDT-style) diagonal would push this toward 0
            // even while the absolute diag looks the same; a healthy Laplacian
            // keeps it ~1. maxRowSumRel = worst |row sum| / diag (null-mode check).
            RealType minDomRatio = 1e30, maxRowSumRel = 0;
            for (int r = 0; r < s.numOwnedDofs; ++r)
            {
                int rs = hRowPtr[r], re = hRowPtr[r + 1];
                if (re == rs) { emptyRows++; continue; }
                int diagIdx = -1;
                RealType offAbs = 0, rowSum = 0;
                for (int k = rs; k < re; ++k)
                {
                    if (hColInd[k] == r) { diagIdx = k; }
                    else                 { offAbs += std::fabs(hVals[k]); }
                    rowSum += hVals[k];
                }
                if (diagIdx < 0) { missingDiag++; continue; }
                RealType d = hVals[diagIdx];
                if (d == RealType(0)) zeroDiag++;
                else if (d < RealType(0)) negDiag++;
                if (d < minDiag) minDiag = d;
                if (d > maxDiag) maxDiag = d;
                if (d > RealType(0) && offAbs > RealType(0))
                {
                    RealType ratio = d / offAbs;          // ~1 for an interior Laplacian row
                    if (ratio < minDomRatio) minDomRatio = ratio;
                    RealType rsr = std::fabs(rowSum) / d;  // ~0 for the constant null mode
                    if (rsr > maxRowSumRel) maxRowSumRel = rsr;
                }
            }
            std::cout << "  [FemGram-health] nnz=" << s.nnzFemGram
                      << " emptyRows=" << emptyRows
                      << " missingDiag=" << missingDiag
                      << " zeroDiag=" << zeroDiag
                      << " negDiag=" << negDiag
                      << " diag range=[" << minDiag << ", " << maxDiag << "] (O(h), == K scale)"
                      << " minDiag/sum|offdiag|=" << minDomRatio << " (~1 healthy, <<1 collapsed)"
                      << " max|rowsum|/diag=" << maxRowSumRel << " (~0 = constant null mode)\n";
        }
        pt.lap("assembly A_fem = D_fem M^-1 D_fem^T (tet, node-driven)");
    }
    } // end else if constexpr tet (DDT operator block)

    // Add M/dt to the velocity matrix diagonal -> (M/dt + nu K).
    {
        int dofBlocks = (s.numOwnedDofs + s.blockSize - 1) / s.blockSize;
        addLumpedMassDiagonalKernel<RealType><<<dofBlocks, s.blockSize>>>(
            s.d_mass.data(), s.d_diagPtr.data(), RealType(1) / dt,
            s.d_valuesVel.data(), s.numOwnedDofs);
        cudaDeviceSynchronize();
    }
    pt.lap("add M/dt (velocity)");

    // DIAGNOSTIC: velocity diffusion matrix (nu K + M/dt) INTERIOR-row consistency
    // across ranks. K is a Laplacian -> its rows sum ~0, so each interior row of
    // (nu K + M/dt) sums to ~ mass[row]/dt -- a PHYSICAL, rank-count-INVARIANT
    // value. The matrix is assembled over OWNED+HALO elements; if a halo element
    // is double-counted (or an owned row's stencil differs across ranks), the
    // interior row-sum will DIFFER on 4 ranks vs 1 -> the diffusion solve injects
    // a bulk perturbation every step (suspected cause of div(u*) 17x on 4 ranks).
    // We report global max |rowsum - mass/dt| over interior owned rows: ~0 if
    // assembly is rank-consistent, large if not.
    {
        // Compare the velocity-matrix DIAGONAL (nu K_diag + mass/dt) across ranks
        // on a per-DOF basis. Uses d_diagPtr indirection -- the SAME proven-safe
        // indexing as addLumpedMassDiagonalKernel above (diagPtr[dof], guarded
        // dp>=0) -- so no rowPtr walk (that crashed: tet rowPtr layout is not a
        // plain owned-row CSR here). We report max and SUM of the K-diagonal
        // part (diag - mass/dt) over owned DOFs; both are rank-count-INVARIANT if
        // the owned+halo assembly is consistent. A rank-VARYING sum => an owned
        // row's stencil differs across ranks (suspected div(u*) 17x cause).
        const int* dptr      = s.d_diagPtr.data();
        const RealType* vv   = s.d_valuesVel.data();
        const RealType* mass = s.d_mass.data();
        RealType invdt = RealType(1) / dt;
        double localKsum = mars::transformReduce(thrust::counting_iterator<int>(0),
            thrust::counting_iterator<int>(s.numOwnedDofs),
            [dptr, vv, mass, invdt] __device__ (int r) -> double {
                int dp = dptr[r];
                if (dp < 0) return 0.0;
                return double(vv[dp] - mass[r] * invdt);   // nu*K diagonal part
            }, 0.0, thrust::plus<double>());
        RealType localKmax = mars::transformReduce(thrust::counting_iterator<int>(0),
            thrust::counting_iterator<int>(s.numOwnedDofs),
            [dptr, vv, mass, invdt] __device__ (int r) -> RealType {
                int dp = dptr[r];
                if (dp < 0) return RealType(0);
                return fabs(vv[dp] - mass[r] * invdt);
            }, RealType(0), thrust::maximum<RealType>());
        auto mt = std::is_same_v<RealType, double> ? MPI_DOUBLE : MPI_FLOAT;
        double gKsum = 0; RealType gKmax = 0;
        MPI_Allreduce(&localKsum, &gKsum, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
        MPI_Allreduce(&localKmax, &gKmax, 1, mt, MPI_MAX, MPI_COMM_WORLD);
        if (s.rank == 0)
            std::cout << "  [Avel-diag check] sum(nu*K_diag over owned)=" << std::scientific
                      << std::setprecision(8) << gKsum << "  max=" << gKmax << std::defaultfloat
                      << "  (BOTH rank-count-INVARIANT if owned+halo assembly is consistent; "
                      << "rank-varying => the bug)\n";
    }

    // Probe: dump master row stats on each rank that owns masters. Gated by
    // MARS_PERIODIC_AVEL_DBG=1. Distinguishes:
    //   (a) diag == expected single-rank value + sumAbsOff > 0 -> seam coupling
    //       made it into the master row. Bug is elsewhere.
    //   (b) diag << expected -> slave-side stiffness never reached master row.
    //       Either cstone didn't deliver the periodic-image element to this
    //       rank, OR the assembler on this rank skipped its scatter.
    if (std::getenv("MARS_PERIODIC_AVEL_DBG") != nullptr
        && s.bcKind == NSStepper<KeyType, RealType, ElementTag>::BCKind::Periodic
        && s.periodicMap != nullptr
        && !s.periodicMap->cross_.d_recvOwnedMasterIds_.empty())
    {
        const auto& xr = s.periodicMap->cross_;
        int firstMasterNode = -1;
        cudaMemcpy(&firstMasterNode, xr.d_recvOwnedMasterIds_.data(),
                   sizeof(int), cudaMemcpyDeviceToHost);
        if (firstMasterNode >= 0 && firstMasterNode < int(s.nodeCount))
        {
            int masterDof = -1;
            cudaMemcpy(&masterDof, s.d_node_to_dof.data() + firstMasterNode,
                       sizeof(int), cudaMemcpyDeviceToHost);
            if (masterDof >= 0 && masterDof < s.numOwnedDofs)
            {
                int rowOff[2] = {0, 0};
                cudaMemcpy(rowOff, s.d_rowPtr.data() + masterDof,
                           2 * sizeof(int), cudaMemcpyDeviceToHost);
                int rowLen = rowOff[1] - rowOff[0];
                std::vector<RealType> rowVals(rowLen);
                cudaMemcpy(rowVals.data(),
                           s.d_valuesVel.data() + rowOff[0],
                           rowLen * sizeof(RealType), cudaMemcpyDeviceToHost);
                int diagIdx = -1;
                cudaMemcpy(&diagIdx, s.d_diagPtr.data() + masterDof,
                           sizeof(int), cudaMemcpyDeviceToHost);
                double diag = 0.0, sumAbsOff = 0.0, maxAbsOff = 0.0;
                int nnzOff = 0;
                int diagLocal = diagIdx - rowOff[0];
                for (int j = 0; j < rowLen; ++j)
                {
                    double v = double(rowVals[j]);
                    if (j == diagLocal) { diag = v; }
                    else if (v != 0.0)
                    {
                        ++nnzOff;
                        sumAbsOff += std::fabs(v);
                        if (std::fabs(v) > maxAbsOff) maxAbsOff = std::fabs(v);
                    }
                }
                std::cerr << "[avel-probe rank " << s.rank
                          << "] masterNode=" << firstMasterNode
                          << " masterDof=" << masterDof
                          << " rowLen=" << rowLen
                          << " diag=" << diag
                          << " nnzOff=" << nnzOff
                          << " sumAbsOff=" << sumAbsOff
                          << " maxAbsOff=" << maxAbsOff
                          << " (expect interior diag ~ 2.45 nnzOff~17 sumAbs~0.04)"
                          << std::endl;
            }
        }
    }

    // BDF2 velocity matrix: same K but with mass coefficient 3/(2 dt) instead
    // of 1/dt. Built as a copy of d_valuesVel BEFORE M/dt was added, then
    // M-diagonal increment of 3/(2 dt). Equivalently: start from current
    // d_valuesVel (which has M/dt added) and add an EXTRA 1/(2 dt) of mass
    // to upgrade the diagonal from M/dt to 3M/(2 dt).
    if (s.useBdf2)
    {
        s.d_valuesVel_bdf2.resize(s.d_valuesVel.size());
        thrust::copy(thrust::device,
                     thrust::device_pointer_cast(s.d_valuesVel.data()), thrust::device_pointer_cast(s.d_valuesVel.data() + s.d_valuesVel.size()),
                     thrust::device_pointer_cast(s.d_valuesVel_bdf2.data()));
        int dofBlocks = (s.numOwnedDofs + s.blockSize - 1) / s.blockSize;
        addLumpedMassDiagonalKernel<RealType><<<dofBlocks, s.blockSize>>>(
            s.d_mass.data(), s.d_diagPtr.data(), RealType(1) / (RealType(2) * dt),
            s.d_valuesVel_bdf2.data(), s.numOwnedDofs);
        cudaDeviceSynchronize();
        pt.lap("BDF2 velocity matrix (3M/(2dt) + nu K)");
    }
    // Remember the dt the diffusion mass diagonals were baked with, so an
    // adaptive-CFL dt change can patch them (see matrixDt + the diffusion step).
    s.matrixDt = dt;

    // Global bounding box for BC marking. Reduce locally then MPI_Allreduce.
    auto xb = thrust::device_pointer_cast(d_x.data());
    auto yb = thrust::device_pointer_cast(d_y.data());
    auto zb = thrust::device_pointer_cast(d_z.data());
    RealType lxmin = mars::reduce(xb, xb + s.nodeCount, RealType(1e30),  thrust::minimum<RealType>());
    RealType lxmax = mars::reduce(xb, xb + s.nodeCount, RealType(-1e30), thrust::maximum<RealType>());
    RealType lymin = mars::reduce(yb, yb + s.nodeCount, RealType(1e30),  thrust::minimum<RealType>());
    RealType lymax = mars::reduce(yb, yb + s.nodeCount, RealType(-1e30), thrust::maximum<RealType>());
    RealType lzmin = mars::reduce(zb, zb + s.nodeCount, RealType(1e30),  thrust::minimum<RealType>());
    RealType lzmax = mars::reduce(zb, zb + s.nodeCount, RealType(-1e30), thrust::maximum<RealType>());

    auto mpiType = std::is_same_v<RealType, double> ? MPI_DOUBLE : MPI_FLOAT;
    MPI_Allreduce(&lxmin, &s.xmin, 1, mpiType, MPI_MIN, MPI_COMM_WORLD);
    MPI_Allreduce(&lxmax, &s.xmax, 1, mpiType, MPI_MAX, MPI_COMM_WORLD);
    MPI_Allreduce(&lymin, &s.ymin, 1, mpiType, MPI_MIN, MPI_COMM_WORLD);
    MPI_Allreduce(&lymax, &s.ymax, 1, mpiType, MPI_MAX, MPI_COMM_WORLD);
    MPI_Allreduce(&lzmin, &s.zmin, 1, mpiType, MPI_MIN, MPI_COMM_WORLD);
    MPI_Allreduce(&lzmax, &s.zmax, 1, mpiType, MPI_MAX, MPI_COMM_WORLD);
    s.bboxEps = RealType(1e-10) * std::max({s.xmax - s.xmin, s.ymax - s.ymin, s.zmax - s.zmin});

    // PSPG auto-tau: tau = beta*h^2 (a LENGTH^2), beta=1/24, h = mean cell size =
    // cbrt(bbox_volume/elementCount). Same h the (dead) BD auto-tau uses. tau is the
    // implicit-PSPG strength added as tau*L to the DDT operator. Start weak (1/24);
    // --pspg-tau overrides. Global mean h keeps tau*L a weak, bounded perturbation
    // of A even on tiny boundary-layer cells (avoids per-cell over-stabilization).
    {
        RealType bx = std::max(RealType(1e-30), s.xmax - s.xmin);
        RealType by = std::max(RealType(1e-30), s.ymax - s.ymin);
        RealType bz = std::max(RealType(1e-30), s.zmax - s.zmin);
        RealType h  = std::cbrt((bx * by * bz) / RealType(std::max<size_t>(1, s.elementCount)));
        s.pspgTauAuto = h * h / RealType(24);
        if (s.rank == 0 && s.usePSPG)
            std::cout << "  [pspg] auto tau = " << std::scientific << s.pspgTauAuto
                      << " (= h^2/24, h=" << h << ")" << std::defaultfloat << "\n";
    }
    pt.lap("global bbox");

    // STABILIZED-K (the production equal-order method): add PSPG tau*L to K so
    // the K-path solves (K + tau*L). The exact-projection Gram operator A_fem is
    // AMG-unsolvable on the big mesh (dense non-M-matrix Gram product AMG can't
    // coarsen), and bare K does not project (no stabilization -> residual
    // divergence accumulates -> blowup). (K + tau*L) is an AMG-friendly Laplacian
    // (K and L are both SPD Laplacians) AND tau*L damps the equal-order
    // checkerboard / bounds the residual divergence that the FEM-gradient
    // corrector + PISO then drive down. tau = beta*h^2 (pspgTauAuto, computed
    // just above). Same kernel the DDT path uses, here pointed at K's CSR
    // (d_rowPtr/d_colInd -> d_valuesPre). Tet-only; gated on usePSPG so no flag
    // leaves K bare (legacy). Done here (after tau, before the pin) so the pin
    // and the Apre wrap see the stabilized operator.
    // --rc-implicit REPLACES PSPG rather than stacking with it. tau*L is a plain pressure
    // Laplacian with no relation to the mass flux; the Rhie-Chow sensitivity IS the flux's own
    // pressure dependence. Running both would be two stabilizations of different physical
    // dimension on one operator, which is what made every earlier measurement unattributable.
    // --rc-implicit: the implicit HALF of Rhie-Chow, exactly as OpenAccel assembles it.
    //
    // Theirs (pressureCorrectionAssemblerElemTerms.cpp:548): the matrix gets
    //     lhsfac = -rho*D * (dNdx_c . A_ip)      scattered +rowL / -rowR
    // and the FLUX separately carries the full difference -rho*D*(grad p - Gp).A.
    //
    // On P1 tets that matrix term collapses to a scaled Galerkin stiffness -- B_i = -Vol*gradN_i,
    // verified to 6.7e-16 in scripts/rc_algebra_check.py. That is TRUE OF THEIRS TOO, and it is
    // not a defect: the Rhie-Chow physics is in the flux DIFFERENCE, and the matrix half exists so
    // the operator knows about the grad p dependence the flux carries. Without it the solve drives
    // div(stabilized flux) to zero using an operator blind to the stabilization, and the mismatch
    // comes back as raw divergence -- measured div*L/U = 2338 against a 2.16 baseline, unchanged
    // by three SIMPLE outer correctors.
    //
    // So this REQUIRES --vms-stab: matrix half here, full explicit difference on the RHS. That
    // pair is their structure. (An earlier note here called this "no Rhie-Chow" and disarmed it;
    // the algebra was right and the conclusion was wrong.)
    if ((s.useRcImplicit || s.useRcOnly) && s.outletBeta < RealType(0)
        && std::is_same_v<ElementTag, TetTag> && s.elementCount > 0)
    {
        // --rc-only: K goes away entirely, because in their structure the RC sensitivity IS the
        // pressure Laplacian. --rc-implicit keeps K and adds the sensitivity on top, which is the
        // smaller step but is NOT their operator: with D ~ dtEff/rho the sensitivity and K carry
        // the same Laplacian, so that mode roughly doubles the pressure diffusion.
        if (s.useRcOnly)
        {
            thrust::fill(thrust::device_pointer_cast(s.d_valuesPre.data()),
                         thrust::device_pointer_cast(s.d_valuesPre.data() + s.d_valuesPre.size()),
                         RealType(0));
            cudaDeviceSynchronize();
        }
        // The SAME per-node D the flux term uses. Built here rather than reused from the step so
        // the operator cannot silently drift from the flux -- if these two ever disagree the solve
        // is inconsistent again, which is the whole bug this fixes.
        cstone::DeviceVector<RealType> d_rcD(s.nodeCount, RealType(0));
        const RealType tauFallback = s.rhieChowTau > RealType(0) ? s.rhieChowTau : RealType(0);
        {
            int nB = int((s.nodeCount + s.blockSize - 1) / s.blockSize);
            buildVmsNodalTauKernel<RealType><<<nB, s.blockSize>>>(
                s.d_diagPtr.data(),
                (s.d_valuesVel_bdf2.size() > 0 ? s.d_valuesVel_bdf2.data() : s.d_valuesVel.data()),
                s.d_node_to_dof.data(), s.d_mass.data(), s.rhoCached, tauFallback,
                d_rcD.data(), s.nodeCount, s.numOwnedDofs);
            cudaDeviceSynchronize();
            s.domain.exchangeNodeHalo(d_rcD);   // both SCS endpoints are read
            if (s.relaxU > RealType(0) && s.relaxU < RealType(1))
                thrust::transform(thrust::device, thrust::device_pointer_cast(d_rcD.data()), thrust::device_pointer_cast(d_rcD.data() + d_rcD.size()), thrust::device_pointer_cast(d_rcD.data()),
                                  [a = s.relaxU] __device__(RealType v) { return a * v; });
        }
        // Match the RHS coefficient exactly. bdfStep is 0 at setup so this is rho/dt; the
        // product (rho/dtEff)*D is nearly dt-independent (see the kernel's derivation), so the
        // 1.5x that BDF2 later introduces in dtEff is cancelled by the same change in a_P.
        // rho/dtEff, matching buildPressureRhsKernel's coef. useBdf2 defaults ON and the momentum
        // diagonal read below is the BDF2 one, so pairing it with rho/dt would leave the
        // sensitivity at 2/3 of the value the flux requires.
        if (s.rank == 0)
        {
            double f0 = std::sqrt(mars::transformReduce(
                thrust::device_pointer_cast(s.d_valuesPre.data()),
                thrust::device_pointer_cast(s.d_valuesPre.data() + s.nnz),
                [] __device__(RealType v) -> double { return double(v) * double(v); },
                0.0, thrust::plus<double>()));
            std::cout << "  [rc-dbg] |K|_F before RC = " << std::scientific << f0
                      << std::defaultfloat << "\n";
        }
        const RealType dtEffSetup     = (s.useBdf2 && s.d_valuesVel_bdf2.size() > 0)
                                            ? (RealType(2) * s.dtCached / RealType(3))
                                            : s.dtCached;
        const RealType rcRhoOverDtEff = s.rhoCached / dtEffSetup;
        // ALL elements, not just owned. Every other matrix assembler in this file loops
        // s.elementCount (= owned + halo) and relies on the owned-ROW filter inside the scatter.
        // The double-count hazard the divergence kernel warns about exists only because divAccNode
        // is reverse-halo-folded afterwards; a CSR assembly has no such fold, so looping owned-only
        // simply under-assembles every rank-boundary row.
        const size_t startE = 0;
        const size_t numL   = s.elementCount;
        if (numL > 0)
        {
            int eB = int((numL + s.blockSize - 1) / s.blockSize);
            assembleRhieChowSensitivityTetKernel<KeyType, RealType><<<eB, s.blockSize>>>(
                std::get<0>(d_conn).data(), std::get<1>(d_conn).data(),
                std::get<2>(d_conn).data(), std::get<3>(d_conn).data(),
                s.domain.getNodeX().data(), s.domain.getNodeY().data(), s.domain.getNodeZ().data(),
                s.d_areaVec_x.data(), s.d_areaVec_y.data(), s.d_areaVec_z.data(),
                thrust::raw_pointer_cast(d_rcD.data()), tauFallback, rcRhoOverDtEff,
                s.d_node_to_dof.data(), d_nodeOwnership.data(),
                s.d_rowPtr.data(), s.d_colInd.data(), s.numOwnedDofs,
                s.d_valuesPre.data(), startE, numL);
            cudaDeviceSynchronize();
        }
        // Measure what actually landed in the matrix. Reasoning about this three different ways
        // did not settle whether the contribution was reaching the solve; a norm does.
        {
            auto frob = [&] () -> double {
                return std::sqrt(mars::transformReduce(
                    thrust::device_pointer_cast(s.d_valuesPre.data()),
                    thrust::device_pointer_cast(s.d_valuesPre.data() + s.nnz),
                    [] __device__(RealType v) -> double { return double(v) * double(v); },
                    0.0, thrust::plus<double>()));
            };
            double dmin = mars::reduce(thrust::device_pointer_cast(d_rcD.data()), thrust::device_pointer_cast(d_rcD.data() + d_rcD.size()),
                                         1e300, thrust::minimum<RealType>());
            double dmax = mars::reduce(thrust::device_pointer_cast(d_rcD.data()), thrust::device_pointer_cast(d_rcD.data() + d_rcD.size()),
                                         -1e300, thrust::maximum<RealType>());
            if (s.rank == 0)
                std::cout << "  [rc-dbg] |K|_F after RC = " << std::scientific << frob()
                          << "   D range = [" << dmin << ", " << dmax << "]"
                          << "   rho/dtEff = " << rcRhoOverDtEff
                          << "   coef = (rho/dtEff)*D_max = " << (rcRhoOverDtEff * dmax)
                          << std::defaultfloat << "\n";
        }
        if (s.rank == 0)
            std::cout << (s.useRcOnly
                              ? "  [pressure-K] operator IS the Rhie-Chow sensitivity (K zeroed) --"
                                " OpenAccel's literal structure, one term one D"
                              : "  [pressure-K] Rhie-Chow sensitivity ADDED to K -- consistent with"
                                " the flux, but K already carries a D-weighted Laplacian")
                      << "  (D = alpha_u*V/(a_P*rho), the SAME D as the flux); PSPG tau*L NOT"
                         " applied\n";
    }
    else if (s.usePSPG && std::is_same_v<ElementTag, TetTag> && s.elementCount > 0)
    {
        RealType tauL = (s.pspgTau > RealType(0)) ? s.pspgTau : s.pspgTauAuto;
        if (tauL > RealType(0))
        {
            int eB = int((s.elementCount + s.blockSize - 1) / s.blockSize);
            assemblePSPGStiffnessTetKernel<KeyType, RealType><<<eB, s.blockSize>>>(
                std::get<0>(d_conn).data(), std::get<1>(d_conn).data(),
                std::get<2>(d_conn).data(), std::get<3>(d_conn).data(),
                s.domain.getNodeX().data(), s.domain.getNodeY().data(), s.domain.getNodeZ().data(),
                s.d_node_to_dof.data(), d_nodeOwnership.data(),
                s.d_rowPtr.data(), s.d_colInd.data(), s.numOwnedDofs,
                tauL, s.d_valuesPre.data(), s.elementCount);
            cudaDeviceSynchronize();
            if (s.rank == 0)
                std::cout << "  [pressure-K] assembled PSPG tau*L into K (tau="
                          << std::scientific << tauL << std::defaultfloat
                          << ") -> solving (K + tau*L)\n";
        }
    }

    // BC mask + cavity target velocity.
    s.d_isBdryDof.resize(s.numOwnedDofs);
    thrust::fill(thrust::device_pointer_cast(s.d_isBdryDof.data()),
                 thrust::device_pointer_cast(s.d_isBdryDof.data() + s.numOwnedDofs),
                 uint8_t(0));
    s.d_uTarget.resize(s.nodeCount);
    s.d_vTarget.resize(s.nodeCount);
    s.d_wTarget.resize(s.nodeCount);
    {
        int nBlocks = (s.nodeCount + s.blockSize - 1) / s.blockSize;
        using BCK = typename NSStepper<KeyType, RealType, ElementTag>::BCKind;
        if (s.bcKind == BCK::Cavity)
        {
            markCavityBCKernel<RealType><<<nBlocks, s.blockSize>>>(
                d_x.data(), d_y.data(), d_z.data(),
                d_nodeOwnership.data(), s.d_node_to_dof.data(),
                s.d_isBdryDof.data(),
                s.d_uTarget.data(), s.d_vTarget.data(), s.d_wTarget.data(),
                s.nodeCount, s.xmin, s.xmax, s.ymin, s.ymax, s.zmin, s.zmax,
                s.bboxEps, s.lidU, s.numOwnedDofs);
        }
        else if (s.bcKind == BCK::Channel)
        {
            markChannelBCKernel<RealType><<<nBlocks, s.blockSize>>>(
                d_x.data(), d_y.data(), d_z.data(),
                d_nodeOwnership.data(), s.d_node_to_dof.data(),
                s.d_isBdryDof.data(),
                s.d_uTarget.data(), s.d_vTarget.data(), s.d_wTarget.data(),
                s.nodeCount, s.xmin, s.xmax, s.ymin, s.ymax, s.zmin, s.zmax,
                s.bboxEps, s.Uinf, s.numOwnedDofs);
        }
        else if (s.bcKind == BCK::Pump)
        {
            // BC: per-side-set Dirichlet driven by the local-node lists
            // populated by the driver. Build host arrays then copy to device:
            //   - isBdryDof[dof] = 1 for nodes on walls/inlet/extra.
            //   - uTarget/vTarget/wTarget per side-set.
            // Pressure BC (outlet) is handled in the pressure-BC block below.
            std::vector<uint8_t> hostIsBdry(s.numOwnedDofs, 0);
            std::vector<RealType> hostUTgt(s.nodeCount, RealType(0));
            std::vector<RealType> hostVTgt(s.nodeCount, RealType(0));
            std::vector<RealType> hostWTgt(s.nodeCount, RealType(0));
            // Mirror node_to_dof + ownership to host so we can resolve DOF IDs.
            std::vector<int> hostNodeToDof(s.nodeCount, -1);
            std::vector<uint8_t> hostOwn(s.nodeCount, 0);
            thrust::copy(thrust::device_pointer_cast(s.d_node_to_dof.data()),
                         thrust::device_pointer_cast(s.d_node_to_dof.data() + s.nodeCount),
                         hostNodeToDof.begin());
            thrust::copy(thrust::device_pointer_cast(d_nodeOwnership.data()),
                         thrust::device_pointer_cast(d_nodeOwnership.data() + s.nodeCount),
                         hostOwn.begin());

            auto tag = [&] (const std::vector<int>& nodes, RealType u, RealType v, RealType w) {
                for (int li : nodes)
                {
                    if (li < 0 || (size_t)li >= s.nodeCount) continue;
                    // Target velocity is set on EVERY local copy (owned or ghost)
                    // so predictor/corrector see consistent values across rank
                    // boundaries.
                    hostUTgt[li] = u;
                    hostVTgt[li] = v;
                    hostWTgt[li] = w;
                    // Dirichlet mask is per OWNED DOF only.
                    if (hostOwn[li] != 1) continue;
                    int dof = hostNodeToDof[li];
                    if (dof < 0 || dof >= s.numOwnedDofs) continue;
                    hostIsBdry[dof] = 1;
                }
            };
            // Per-node inlet variant: same scatter as tag() but each node gets
            // its own (u,v,w). Used when the driver supplied per-node normals.
            auto tagPerNode = [&] (const std::vector<int>& nodes,
                                   const std::vector<RealType>& u,
                                   const std::vector<RealType>& v,
                                   const std::vector<RealType>& w) {
                for (size_t k = 0; k < nodes.size(); ++k)
                {
                    int li = nodes[k];
                    if (li < 0 || (size_t)li >= s.nodeCount) continue;
                    hostUTgt[li] = u[k];
                    hostVTgt[li] = v[k];
                    hostWTgt[li] = w[k];
                    if (hostOwn[li] != 1) continue;
                    int dof = hostNodeToDof[li];
                    if (dof < 0 || dof >= s.numOwnedDofs) continue;
                    hostIsBdry[dof] = 1;
                }
            };

            tag(s.wallNodes,    RealType(0),     RealType(0), RealType(0));
            // FIX B (pumpDp>0): the inlet is driven by a PRESSURE Dirichlet (set in
            // the pressure-BC block), NOT a velocity Dirichlet. Do NOT tag the inlet
            // here -- it must stay out of d_isBdryDof/uTarget so the corrector is
            // free to drive its velocity from the interior pressure gradient.
            // fluxNeumann: same reasoning as FIX B, different mechanism. The inlet flux
            // is imposed through the pressure RHS (S_target), so the inlet velocity must
            // stay FREE -- locking it here is exactly the inconsistency that makes the
            // opening-flux source blow up.
            if (s.pumpDp <= RealType(0) && !s.fluxNeumann)
            {
                const bool inletPerNode =
                    s.inletDirXPerNode.size() == s.inletNodes.size() &&
                    s.inletDirYPerNode.size() == s.inletNodes.size() &&
                    s.inletDirZPerNode.size() == s.inletNodes.size() &&
                    !s.inletNodes.empty();
                if (inletPerNode)
                {
                    std::vector<RealType> ui(s.inletNodes.size()), vi(s.inletNodes.size()),
                                          wi(s.inletNodes.size());
                    for (size_t k = 0; k < s.inletNodes.size(); ++k)
                    {
                        ui[k] = RealType(s.Uinf * s.inletDirXPerNode[k]);
                        vi[k] = RealType(s.Uinf * s.inletDirYPerNode[k]);
                        wi[k] = RealType(s.Uinf * s.inletDirZPerNode[k]);
                    }
                    tagPerNode(s.inletNodes, ui, vi, wi);
                }
                else
                {
                    tag(s.inletNodes,   RealType(s.Uinf * s.inletDirX),
                                        RealType(s.Uinf * s.inletDirY),
                                        RealType(s.Uinf * s.inletDirZ));
                }
            }
            tag(s.extraNodes,   RealType(s.Uinf), RealType(0), RealType(0));
            // Mass-conserving outlet: velocity-Dirichlet outflow along the
            // outward normal, sized to remove the inlet flux. Only when the
            // driver set outletU > 0; otherwise the outlet stays natural-Neumann
            // (legacy) and only gets the p=0 pressure Dirichlet below.
            // FIX B (pumpDp>0): outlet velocity stays FREE (driven by the p=0
            // Dirichlet + interior gradient), so never velocity-tag it.
            // fluxNeumann: the outlet flux is imposed through the pressure RHS too, so
            // its velocity also stays free.
            if (s.pumpDp <= RealType(0) && !s.fluxNeumann && s.outletU > RealType(0))
                tag(s.outletNodes, RealType(s.outletU * s.outletDirX),
                                       RealType(s.outletU * s.outletDirY),
                                       RealType(s.outletU * s.outletDirZ));

            thrust::copy(hostIsBdry.begin(), hostIsBdry.end(),
                         thrust::device_pointer_cast(s.d_isBdryDof.data()));
            thrust::copy(hostUTgt.begin(), hostUTgt.end(),
                         thrust::device_pointer_cast(s.d_uTarget.data()));
            thrust::copy(hostVTgt.begin(), hostVTgt.end(),
                         thrust::device_pointer_cast(s.d_vTarget.data()));
            thrust::copy(hostWTgt.begin(), hostWTgt.end(),
                         thrust::device_pointer_cast(s.d_wTarget.data()));
            if (s.rank == 0)
            {
                std::cout << "  BC: " << s.wallNodes.size()  << " wall nodes (no-slip), "
                          << s.inletNodes.size() << " inlet nodes (u=" << s.Uinf << "), "
                          << s.extraNodes.size() << " extra nodes (u=" << s.Uinf << ")\n";
            }
        }
        // Periodic: no boundary DOFs (mask stays zero) and no per-node targets
        // (targets stay zero; predictor/corrector write the field on every node).
        cudaDeviceSynchronize();
    }

    // DIAGNOSTIC: global count of OWNED Dirichlet-velocity DOFs (d_isBdryDof==1)
    // and the owned-sum of |uTarget|^2. Both are rank-count-INVARIANT: a global
    // node is owned by exactly one rank, so summed over ranks the tagged-DOF
    // count and the target energy must MATCH the single-rank values. If 4-rank
    // differs from 1-rank, BC nodes are being dropped or double-counted across
    // ranks -- the direct cause of u* (and KE*) differing from step 1.
    {
        const uint8_t* bnd = s.d_isBdryDof.data();
        long long locBnd = mars::transformReduce(thrust::counting_iterator<int>(0),
            thrust::counting_iterator<int>(s.numOwnedDofs),
            [bnd] __device__ (int d) -> long long { return bnd[d] ? 1LL : 0LL; },
            0LL, thrust::plus<long long>());
        // owned-sum of |uTarget|^2 over Dirichlet nodes (positive => no cancel).
        const uint8_t* ownPtr = d_nodeOwnership.data();
        const int* dofPtr     = s.d_node_to_dof.data();
        const uint8_t* bnode  = (s.d_isBdryNode.size() == s.nodeCount) ? s.d_isBdryNode.data() : nullptr;
        const RealType* uT = s.d_uTarget.data();
        const RealType* vT = s.d_vTarget.data();
        const RealType* wT = s.d_wTarget.data();
        double locTgt = mars::transformReduce(thrust::counting_iterator<size_t>(0),
            thrust::counting_iterator<size_t>(s.nodeCount),
            [ownPtr, dofPtr, uT, vT, wT] __device__ (size_t i) -> double {
                if (ownPtr[i] != 1 || dofPtr[i] < 0) return 0.0;
                double u = uT[i], v = vT[i], w = wT[i];
                return u*u + v*v + w*w;
            }, 0.0, thrust::plus<double>());
        (void)bnode;
        long long gBnd = 0; double gTgt = 0;
        MPI_Allreduce(&locBnd, &gBnd, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
        MPI_Allreduce(&locTgt, &gTgt, 1, MPI_DOUBLE,    MPI_SUM, MPI_COMM_WORLD);
        if (s.rank == 0)
            std::cout << "  [bc-count check] owned Dirichlet-vel DOFs (sum over ranks)=" << gBnd
                      << "  sum|uTarget|^2(owned)=" << std::scientific << std::setprecision(8) << gTgt
                      << std::defaultfloat << "  (BOTH rank-count-INVARIANT; differ 1 vs 4 => BC nodes dropped/doubled)\n";
    }

    // Sync ghost slots of the target arrays so per-node corrector/predictor
    // can read them on owned-boundary nodes even when those nodes are touched
    // by ghost elements on other ranks.
    s.domain.exchangeNodeHalo(s.d_uTarget);
    s.domain.exchangeNodeHalo(s.d_vTarget);
    s.domain.exchangeNodeHalo(s.d_wTarget);
    // Snapshot the full-strength target so --source-ramp-steps can scale from the base.
    s.d_uTargetBase = s.d_uTarget;
    s.d_vTargetBase = s.d_vTarget;
    s.d_wTargetBase = s.d_wTarget;
    pt.lap("BC mark + target velocity");

    // d_dofToNode is needed for column-zero enforcement below. The pressure
    // DDT path builds it later (line ~3291) but we need it earlier for the
    // velocity periodic-XR column-zero step. Build once here; subsequent
    // re-builds in the DDT block are idempotent (same input, same output).
    if (s.d_dofToNode.size() != size_t(s.numTotalDofs))
    {
        s.d_dofToNode.resize(s.numTotalDofs);
        thrust::fill(thrust::device_pointer_cast(s.d_dofToNode.data()),
                     thrust::device_pointer_cast(s.d_dofToNode.data() + s.numTotalDofs),
                     -1);
        int nodeBlocks = int((s.nodeCount + s.blockSize - 1) / s.blockSize);
        buildDofToNodeKernel<<<nodeBlocks, s.blockSize>>>(
            s.d_node_to_dof.data(), s.d_dofToNode.data(),
            s.numTotalDofs, s.nodeCount);
        cudaDeviceSynchronize();
    }

    // Build the per-NODE velocity-Dirichlet mask + halo-exchange it so the
    // symmetric column-zero step on s.d_valuesVel below hits ghost copies of
    // Dirichlet nodes on non-owning ranks. Mirrors the DDT pattern around
    // line ~3429-3460 (d_isPressureBdryNode). Re-uses the generic
    // buildPressureBdryNodeMaskKernel: it takes any per-DOF mask + optional
    // pin and writes the per-NODE result.
    // The cavity needs it for the face flux only (the Rhie-Chow bracket's smooth half without the fixed
    // velocity components, faceFluxRcSmoothMode 1 and 2): its lid and walls are prescribed too. Its
    // columns stay uncleared below, and a cavity without the face flux has no mask, as before.
    if (s.bcKind == NSStepper<KeyType, RealType, ElementTag>::BCKind::Channel
        || s.bcKind == NSStepper<KeyType, RealType, ElementTag>::BCKind::Pump
        || (s.bcKind == NSStepper<KeyType, RealType, ElementTag>::BCKind::Cavity && s.useFaceFlux))
    {
        s.d_isBdryNode.resize(s.nodeCount);
        thrust::fill(thrust::device_pointer_cast(s.d_isBdryNode.data()),
                     thrust::device_pointer_cast(s.d_isBdryNode.data() + s.nodeCount),
                     uint8_t(0));
        {
            int nodeBlocks = int((s.nodeCount + s.blockSize - 1) / s.blockSize);
            const uint8_t* maskPtr = (s.d_isBdryDof.size() > 0)
                                     ? s.d_isBdryDof.data() : nullptr;
            buildPressureBdryNodeMaskKernel<RealType><<<nodeBlocks, s.blockSize>>>(
                s.d_node_to_dof.data(), d_nodeOwnership.data(),
                maskPtr, /*pinDof=*/-1,
                s.d_isBdryNode.data(), s.nodeCount, s.numOwnedDofs);
            cudaDeviceSynchronize();
        }
        // Forward halo via RealType proxy (cstone exchangeNodeHalo is locked
        // to the domain's RealType). Proxy values are 0.0/1.0; cast back via
        // >0.5 threshold. Same pattern as DDT pressure mask exchange.
        {
            cstone::DeviceVector<RealType> d_maskProxy(s.nodeCount, RealType(0));
            thrust::transform(thrust::device,
                              thrust::device_pointer_cast(s.d_isBdryNode.data()),
                              thrust::device_pointer_cast(s.d_isBdryNode.data() + s.nodeCount),
                              thrust::device_pointer_cast(d_maskProxy.data()),
                              [] __device__ (uint8_t v) -> RealType { return v ? RealType(1) : RealType(0); });
            s.domain.exchangeNodeHalo(d_maskProxy);
            thrust::transform(thrust::device,
                              thrust::device_pointer_cast(d_maskProxy.data()),
                              thrust::device_pointer_cast(d_maskProxy.data() + s.nodeCount),
                              thrust::device_pointer_cast(s.d_isBdryNode.data()),
                              [] __device__ (RealType v) -> uint8_t { return (v > RealType(0.5)) ? uint8_t(1) : uint8_t(0); });
            cudaDeviceSynchronize();
        }
        pt.lap("velocity per-node BC mask + halo");
    }

    // Fix Y: ship each cross-rank slave's full assembled velocity row to its
    // master-owner rank and accumulate into the master row. Runs BEFORE the
    // row-zero step below so the slave row still carries its original
    // off-diagonals. After this call, the master row on rank D holds the
    // fully merged equation; the slave row will become a Dirichlet identity
    // a few lines later (enforceBcMatrixKernel + d_isPeriodicXRSlaveDof).
    // Fix Y (cross-rank velocity row sum) is intentionally DISABLED.
    // The DOF-collapse Pass 1 above now redirects ALL slave nodeToDof entries
    // to their master's DOF, including cross-rank pairs where the master is a
    // ghost on this rank. After this, the slave's "row" doesn't exist as a
    // separate owned DOF -- the assembler scatters straight into the master's
    // row via the ghost DOF (cstone's periodic-image halo delivers the rank-A
    // slave-side elements onto rank D, where the master is owned). No row-sum
    // exchange needed; same flow as single-rank periodic.

    // Path-B mask: flag owned slave DOFs of cross-rank periodic pairs. The
    // sparsity builder didn't emit slave_row<->master_ghost_col edges on
    // slave-owner ranks (MARS_PERIODIC_XR_SYMCHECK proved A_local=0), so the
    // assembled slave row is structurally non-symmetric. Make it a Dirichlet
    // identity row instead; the post-solve crossRankPeriodicBroadcastDof
    // restores x[slave]:=x[master_owned_D] via MPI.
    s.d_isPeriodicXRSlaveDof.resize(s.numOwnedDofs);
    thrust::fill(thrust::device_pointer_cast(s.d_isPeriodicXRSlaveDof.data()),
                 thrust::device_pointer_cast(s.d_isPeriodicXRSlaveDof.data() + s.numOwnedDofs),
                 uint8_t(0));
    if (s.bcKind == NSStepper<KeyType, RealType, ElementTag>::BCKind::Periodic
        && s.periodicMap != nullptr
        && !s.periodicMap->cross_.d_sendOwnedSlaveIds_.empty())
    {
        int nSend = int(s.periodicMap->cross_.d_sendOwnedSlaveIds_.size());
        int blk = (nSend + s.blockSize - 1) / s.blockSize;
        markPeriodicXRSlaveDofKernel<<<blk, s.blockSize>>>(
            s.periodicMap->cross_.d_sendOwnedSlaveIds_.data(),
            s.d_node_to_dof.data(),
            nSend, s.numOwnedDofs,
            s.d_isPeriodicXRSlaveDof.data());
        cudaDeviceSynchronize();
    }

    // Per-NODE Path-B mask for symmetric column enforcement. The d_isPeriodicXRSlaveDof
    // mask above flags OWNED slave DOFs; this per-NODE version is halo-exchanged so
    // ghost-copies of slave nodes on neighboring ranks also carry the flag. That lets
    // enforceBcColMatrixKernelByNode zero column entries on EVERY rank that has an
    // edge to a slave column. Same pattern as d_isPressureBdryNode at line ~3302.
    s.d_isPeriodicXRSlaveNode.resize(s.nodeCount);
    thrust::fill(thrust::device_pointer_cast(s.d_isPeriodicXRSlaveNode.data()),
                 thrust::device_pointer_cast(s.d_isPeriodicXRSlaveNode.data() + s.nodeCount),
                 uint8_t(0));
    // Halo-exchange ALWAYS runs on every rank in Periodic mode, regardless of
    // whether THIS rank has local slaves: exchangeNodeHalo is an MPI collective.
    // Earlier version gated the entire block on !cross_.d_sendOwnedSlaveIds_.empty()
    // -- rank 0 (master-owner, no local slaves) skipped while ranks 1/2/3 entered
    // and called exchangeNodeHalo -> classic MPI deadlock. The scatter that
    // populates the mask is INSIDE its own !empty() guard so the H2D side of
    // the scatter doesn't index into a zero-sized array.
    if (s.bcKind == NSStepper<KeyType, RealType, ElementTag>::BCKind::Periodic
        && s.periodicMap != nullptr)
    {
        if (!s.periodicMap->cross_.d_sendOwnedSlaveIds_.empty())
        {
            int nSend = int(s.periodicMap->cross_.d_sendOwnedSlaveIds_.size());
            // Tiny scatter kernel inlined as a thrust::for_each: for each entry in
            // d_sendOwnedSlaveIds_, set d_isPeriodicXRSlaveNode[node] = 1.
            const int* d_sids = s.periodicMap->cross_.d_sendOwnedSlaveIds_.data();
            uint8_t* d_mask = s.d_isPeriodicXRSlaveNode.data();
            thrust::for_each(thrust::device,
                             thrust::counting_iterator<int>(0),
                             thrust::counting_iterator<int>(nSend),
                             [d_sids, d_mask] __device__ (int i) {
                                 d_mask[d_sids[i]] = 1;
                             });
            cudaDeviceSynchronize();
        }

        // Halo-exchange the mask via a RealType proxy (cstone exchangeNodeHalo is
        // locked to the domain's RealType). Proxy values are 0.0/1.0; threshold
        // 0.5 on the way back. Identical pattern to the pressure-DDT path. Runs
        // on ALL ranks (rank 0 will receive 1s in ghost slots from rank 1/2/3
        // slave-owners; rank 0's interior rows that reference those ghost columns
        // then get column-zeroed correctly).
        if (s.numRanks > 1)
        {
            cstone::DeviceVector<RealType> d_maskProxy(s.nodeCount, RealType(0));
            thrust::transform(thrust::device,
                              thrust::device_pointer_cast(s.d_isPeriodicXRSlaveNode.data()),
                              thrust::device_pointer_cast(s.d_isPeriodicXRSlaveNode.data() + s.nodeCount),
                              thrust::device_pointer_cast(d_maskProxy.data()),
                              [] __device__ (uint8_t v) -> RealType { return v ? RealType(1) : RealType(0); });
            s.domain.exchangeNodeHalo(d_maskProxy);
            thrust::transform(thrust::device,
                              thrust::device_pointer_cast(d_maskProxy.data()),
                              thrust::device_pointer_cast(d_maskProxy.data() + s.nodeCount),
                              thrust::device_pointer_cast(s.d_isPeriodicXRSlaveNode.data()),
                              [] __device__ (RealType v) -> uint8_t { return (v > RealType(0.5)) ? uint8_t(1) : uint8_t(0); });
            cudaDeviceSynchronize();
        }
    }

    // Probe 1: per-rank count of marked slave DOFs. Should be ~equal to
    // d_sendOwnedSlaveIds_.size() on slave-owner ranks, 0 on master-owner
    // (e.g. rank 0). Gated by MARS_PERIODIC_PATHB_DBG=1.
    if (std::getenv("MARS_PERIODIC_PATHB_DBG") != nullptr)
    {
        int sendListSize = s.periodicMap
            ? int(s.periodicMap->cross_.d_sendOwnedSlaveIds_.size()) : 0;
        long long maskOnes = mars::count(
            thrust::device_pointer_cast(s.d_isPeriodicXRSlaveDof.data()),
            thrust::device_pointer_cast(s.d_isPeriodicXRSlaveDof.data() + s.numOwnedDofs),
            uint8_t(1));
        // Probe 1b: per-NODE mask count (post halo-exchange). Rank 0 has no
        // local slaves but should now carry GHOST flags from peer slave-owners,
        // so nodeMaskOnes > 0 on rank 0 too -- proves the halo exchange landed.
        long long nodeMaskOnes = mars::count(
            thrust::device_pointer_cast(s.d_isPeriodicXRSlaveNode.data()),
            thrust::device_pointer_cast(s.d_isPeriodicXRSlaveNode.data() + s.nodeCount),
            uint8_t(1));
        std::cerr << "[pathb-dbg rank " << s.rank
                  << "] mask_ones=" << maskOnes
                  << " send_list_size=" << sendListSize
                  << " numOwnedDofs=" << s.numOwnedDofs
                  << " nodeMaskOnes=" << nodeMaskOnes
                  << " nodeCount=" << s.nodeCount << std::endl;
    }

    // Enforce velocity Dirichlet on the velocity matrix (row=0, diag=1).
    // - Cavity/channel/pump: zero rows + diag=1 for d_isBdryDof slots.
    // - Periodic: zero rows + diag=1 for d_isPeriodicXRSlaveDof slots
    //   (Path B: slave row becomes trivial identity, master row carries the
    //   physics; broadcast + post-solve patch handle the slave value).
    {
        int dofBlocks = (s.numOwnedDofs + s.blockSize - 1) / s.blockSize;
        if (s.bcKind != NSStepper<KeyType, RealType, ElementTag>::BCKind::Periodic)
        {
            enforceBcMatrixKernel<RealType><<<dofBlocks, s.blockSize>>>(
                s.d_isBdryDof.data(), s.d_rowPtr.data(), s.d_colInd.data(),
                s.d_diagPtr.data(), s.d_valuesVel.data(), s.numOwnedDofs);
            if (s.useBdf2 && s.d_valuesVel_bdf2.size() > 0)
            {
                enforceBcMatrixKernel<RealType><<<dofBlocks, s.blockSize>>>(
                    s.d_isBdryDof.data(), s.d_rowPtr.data(), s.d_colInd.data(),
                    s.d_diagPtr.data(), s.d_valuesVel_bdf2.data(), s.numOwnedDofs);
            }
            // Symmetric column-zero for Pump/Channel. The cstone CG used for
            // the velocity solve is textbook symmetric PCG (alpha=rho/pAp);
            // the row-only clear above leaves the velocity matrix asymmetric.
            // With many Dirichlet DOFs (~125k + 5-OOM diag spread on
            // anisotropic boundary-layer cells) the asymmetric perturbation
            // flips pAp sign and breaks SPD: cg_iter_uvw=FAIL on any non-
            // trivial RHS, even at amplitude=1e-5 (validated this session).
            // Cavity is intentionally skipped: its Dirichlet set is sparse
            // enough that the existing asymmetric row-clear converges fine
            // (same rationale as DDT-cavity at lines ~3500-3508).
            //
            // FIX 2 (Dirichlet lift): the col-zero below drops K[row, boundary_col]
            // with no RHS compensation, so the inlet's prescribed velocity adds zero
            // viscous momentum to interior neighbors and the jet dies at the inlet.
            // BEFORE zeroing (matrix still intact) capture the per-component lift
            // lift[row] = sum_col K[row,col]*qTarget[col]; the per-step velocity RHS
            // subtracts it. qTarget is steady for the pump so this is a one-time
            // setup cost. The off-diagonal K entries are identical for Avel and
            // Avel_bdf2 (only the mass diagonal differs, never touched here), so one
            // lift serves both. Gated by useDirichletLift for A/B.
            if ((s.bcKind == NSStepper<KeyType, RealType, ElementTag>::BCKind::Channel
                 || s.bcKind == NSStepper<KeyType, RealType, ElementTag>::BCKind::Pump)
                && s.d_isBdryNode.size() == static_cast<size_t>(s.nodeCount))
            {
                // Pump-only: the lift is the pump through-flow fix. Channel keeps
                // its prior (no-lift) behavior so its regression is untouched.
                if (s.useDirichletLift
                    && s.bcKind == NSStepper<KeyType, RealType, ElementTag>::BCKind::Pump)
                {
                    s.d_velLiftU.resize(s.numOwnedDofs);
                    s.d_velLiftV.resize(s.numOwnedDofs);
                    s.d_velLiftW.resize(s.numOwnedDofs);
                    computeBcColLiftKernelByNode<RealType><<<dofBlocks, s.blockSize>>>(
                        s.d_isBdryNode.data(), s.d_dofToNode.data(), s.numTotalDofs,
                        s.d_rowPtr.data(), s.d_colInd.data(), s.d_valuesVel.data(),
                        s.d_uTarget.data(), s.d_velLiftU.data(), s.numOwnedDofs);
                    computeBcColLiftKernelByNode<RealType><<<dofBlocks, s.blockSize>>>(
                        s.d_isBdryNode.data(), s.d_dofToNode.data(), s.numTotalDofs,
                        s.d_rowPtr.data(), s.d_colInd.data(), s.d_valuesVel.data(),
                        s.d_vTarget.data(), s.d_velLiftV.data(), s.numOwnedDofs);
                    computeBcColLiftKernelByNode<RealType><<<dofBlocks, s.blockSize>>>(
                        s.d_isBdryNode.data(), s.d_dofToNode.data(), s.numTotalDofs,
                        s.d_rowPtr.data(), s.d_colInd.data(), s.d_valuesVel.data(),
                        s.d_wTarget.data(), s.d_velLiftW.data(), s.numOwnedDofs);
                    cudaDeviceSynchronize();
                }
                enforceBcColMatrixKernelByNode<RealType><<<dofBlocks, s.blockSize>>>(
                    s.d_isBdryNode.data(),
                    s.d_node_to_dof.data(), s.d_dofToNode.data(), s.numTotalDofs,
                    s.d_rowPtr.data(), s.d_colInd.data(),
                    s.d_valuesVel.data(), s.numOwnedDofs);
                if (s.useBdf2 && s.d_valuesVel_bdf2.size() > 0)
                {
                    enforceBcColMatrixKernelByNode<RealType><<<dofBlocks, s.blockSize>>>(
                        s.d_isBdryNode.data(),
                        s.d_node_to_dof.data(), s.d_dofToNode.data(), s.numTotalDofs,
                        s.d_rowPtr.data(), s.d_colInd.data(),
                        s.d_valuesVel_bdf2.data(), s.numOwnedDofs);
                }
                cudaDeviceSynchronize();
            }
        }
        else if (s.periodicMap != nullptr)
        {
            // Periodic, conditional-collapse design (pump-pattern): cross-rank
            // slaves keep their own owned DOF. Their rows are real physics
            // rows assembled in full from their owner's xmax-side elements.
            // DO NOT row-zero them -- that would identity-Dirichlet the
            // slave row to u[slave]=0 and kill the field.
            //
            // Slave-master identity is enforced at FIELD EXCHANGE time:
            // crossRankPeriodicBroadcastDof post-solve copies the master's
            // owned value into the slave's owned slot, and standard halo
            // exchange syncs the ghost copies.
        }
        cudaDeviceSynchronize();
    }
    pt.lap("velocity matrix BC");

    // Probe 2: confirm enforceBcMatrixKernel actually zeroed the slave row
    // and set diag=1 on Avel. Read back one cross-rank slave row's diagonal
    // value and the count of nonzero off-diagonal entries on that row.
    if (std::getenv("MARS_PERIODIC_PATHB_DBG") != nullptr
        && s.bcKind == NSStepper<KeyType, RealType, ElementTag>::BCKind::Periodic
        && s.periodicMap != nullptr
        && !s.periodicMap->cross_.d_sendOwnedSlaveIds_.empty())
    {
        const auto& xr = s.periodicMap->cross_;
        int firstSlaveNode = -1;
        {
            std::vector<int> tmp(1);
            cudaMemcpy(tmp.data(), xr.d_sendOwnedSlaveIds_.data(),
                       sizeof(int), cudaMemcpyDeviceToHost);
            firstSlaveNode = tmp[0];
        }
        int slaveDof = -1;
        if (firstSlaveNode >= 0 && firstSlaveNode < int(s.nodeCount))
        {
            std::vector<int> tmp(1);
            cudaMemcpy(tmp.data(),
                       s.d_node_to_dof.data() + firstSlaveNode,
                       sizeof(int), cudaMemcpyDeviceToHost);
            slaveDof = tmp[0];
        }
        if (slaveDof >= 0 && slaveDof < s.numOwnedDofs)
        {
            // Read this row of Avel from CSR.
            std::vector<int> rowOffsets(2);
            cudaMemcpy(rowOffsets.data(),
                       s.d_rowPtr.data() + slaveDof,
                       2 * sizeof(int), cudaMemcpyDeviceToHost);
            int rs = rowOffsets[0], re = rowOffsets[1];
            int nnzInRow = re - rs;
            std::vector<int>      rowCols(nnzInRow);
            std::vector<RealType> rowVals(nnzInRow);
            cudaMemcpy(rowCols.data(),
                       s.d_colInd.data() + rs,
                       nnzInRow * sizeof(int), cudaMemcpyDeviceToHost);
            cudaMemcpy(rowVals.data(),
                       s.d_valuesVel.data() + rs,
                       nnzInRow * sizeof(RealType), cudaMemcpyDeviceToHost);
            int nonzeroOff = 0;
            RealType diagVal = RealType(0), maxOff = RealType(0);
            for (int j = 0; j < nnzInRow; ++j)
            {
                if (rowCols[j] == slaveDof) diagVal = rowVals[j];
                else if (rowVals[j] != RealType(0))
                {
                    ++nonzeroOff;
                    if (std::abs(rowVals[j]) > std::abs(maxOff)) maxOff = rowVals[j];
                }
            }
            std::cerr << "[pathb-dbg rank " << s.rank
                      << "] firstSlaveDof=" << slaveDof
                      << " rowNnz=" << nnzInRow
                      << " diag=" << diagVal
                      << " nonzeroOff=" << nonzeroOff
                      << " maxOffVal=" << maxOff
                      << " (expect: diag=1, nonzeroOff=0 after Path-B mask)"
                      << std::endl;
        }
    }

    // Optional one-shot cross-rank periodic matrix-symmetry diagnostic.
    // For up to N cross-rank pairs, prints A[slave_row, master_ghost_col] on
    // the slave-owner rank vs A[master_row, slave_ghost_col] on the master
    // owner rank. Equal -> matrix is symmetric across the seam. Different
    // -> assembler is producing asymmetric cross-rank coupling. Gated by
    // MARS_PERIODIC_XR_SYMCHECK=1.
    if (std::getenv("MARS_PERIODIC_XR_SYMCHECK") != nullptr
        && s.numRanks > 1
        && s.bcKind == NSStepper<KeyType, RealType, ElementTag>::BCKind::Periodic
        && s.periodicMap != nullptr
        && !s.periodicMap->cross_.peers_.empty())
    {
        const auto& xr   = s.periodicMap->cross_;
        const int numPeers = int(xr.peers_.size());
        const int sendTotal = xr.sendOffsets_.empty() ? 0 : xr.sendOffsets_.back();
        const int recvTotal = xr.recvOffsets_.empty() ? 0 : xr.recvOffsets_.back();

        // Host copies of CSR + DOF map + partner.
        std::vector<int>      h_rowPtr(s.numTotalDofs + 1);
        std::vector<int>      h_colInd(s.nnz);
        std::vector<RealType> h_valsVel(s.nnz);
        std::vector<int>      h_n2d(s.nodeCount);
        std::vector<int>      h_partner(s.nodeCount);
        std::vector<int>      h_sendIds(sendTotal);
        std::vector<int>      h_recvIds(recvTotal);
        cudaMemcpy(h_rowPtr.data(), s.d_rowPtr.data(), (s.numTotalDofs+1)*sizeof(int), cudaMemcpyDeviceToHost);
        cudaMemcpy(h_colInd.data(), s.d_colInd.data(), s.nnz*sizeof(int), cudaMemcpyDeviceToHost);
        cudaMemcpy(h_valsVel.data(), s.d_valuesVel.data(), s.nnz*sizeof(RealType), cudaMemcpyDeviceToHost);
        cudaMemcpy(h_n2d.data(), s.d_node_to_dof.data(), s.nodeCount*sizeof(int), cudaMemcpyDeviceToHost);
        cudaMemcpy(h_partner.data(), s.periodicMap->d_periodicPartner.data(), s.nodeCount*sizeof(int), cudaMemcpyDeviceToHost);
        if (sendTotal > 0)
            cudaMemcpy(h_sendIds.data(), xr.d_sendOwnedSlaveIds_.data(), sendTotal*sizeof(int), cudaMemcpyDeviceToHost);
        if (recvTotal > 0)
            cudaMemcpy(h_recvIds.data(), xr.d_recvOwnedMasterIds_.data(), recvTotal*sizeof(int), cudaMemcpyDeviceToHost);

        // For each peer bucket: we own slaves (sendIds), peer owns the master.
        // We exchange the off-diagonal entry value A[slave_row, master_ghost_col]
        // with the peer, who looks up A[master_row, slave_ghost_col] from its
        // own CSR. Use point-to-point pair-wise exchange via the xr.comm_.
        const int N_PROBE = 4;
        auto mpiType = std::is_same_v<RealType, double> ? MPI_DOUBLE : MPI_FLOAT;

        for (int pi = 0; pi < numPeers; ++pi)
        {
            int peer = xr.peers_[pi];
            int sCnt = xr.sendOffsets_[pi+1] - xr.sendOffsets_[pi];
            int rCnt = xr.recvOffsets_[pi+1] - xr.recvOffsets_[pi];
            int nProbe = std::min(N_PROBE, std::max(sCnt, rCnt));

            // Slave-side: build our list of (our-A_value-at-slave-row-master-col).
            std::vector<RealType> sendVals(nProbe, RealType(0));
            for (int k = 0; k < std::min(nProbe, sCnt); ++k)
            {
                int slave_node = h_sendIds[xr.sendOffsets_[pi] + k];
                int master_ghost_node = h_partner[slave_node];
                int slave_dof = h_n2d[slave_node];
                int master_ghost_dof = (master_ghost_node >= 0)
                                       ? h_n2d[master_ghost_node] : -2;
                if (slave_dof < 0 || slave_dof >= s.numOwnedDofs || master_ghost_dof < 0) continue;
                int rs = h_rowPtr[slave_dof];
                int re = h_rowPtr[slave_dof + 1];
                for (int j = rs; j < re; ++j)
                {
                    if (h_colInd[j] == master_ghost_dof)
                    {
                        sendVals[k] = h_valsVel[j];
                        break;
                    }
                }
            }
            // Master-side: build our list of (our-A_value-at-master-row-slave-col)
            // where the slave is the one peer (sender) will be asking about.
            // We don't know which OUR-owned-master corresponds to which peer-slave
            // by k, so we send both halves and let each side print.
            std::vector<RealType> masterVals(nProbe, RealType(0));
            for (int k = 0; k < std::min(nProbe, rCnt); ++k)
            {
                int master_node = h_recvIds[xr.recvOffsets_[pi] + k];
                int master_dof = h_n2d[master_node];
                if (master_dof < 0 || master_dof >= s.numOwnedDofs) continue;
                // Walk the master row; pick the off-diagonal entry whose column is
                // a GHOST (>= numOwnedDofs) -- that's the slave ghost on this rank.
                int rs = h_rowPtr[master_dof];
                int re = h_rowPtr[master_dof + 1];
                for (int j = rs; j < re; ++j)
                {
                    int col = h_colInd[j];
                    if (col >= s.numOwnedDofs)
                    {
                        masterVals[k] = h_valsVel[j];
                        break;
                    }
                }
            }
            // Send our slave-side values; receive peer's master-side values for our slaves.
            std::vector<RealType> peerMasterVals(nProbe, RealType(0));
            MPI_Sendrecv(masterVals.data(), nProbe, mpiType, peer, 0xBEEF,
                         peerMasterVals.data(), nProbe, mpiType, peer, 0xBEEF,
                         xr.comm_, MPI_STATUS_IGNORE);
            // Print on the SLAVE-owner side (where sCnt > 0). Rank 0 typically
            // owns masters and has sCnt=0; the slave-owning ranks are the
            // meaningful side for this check.
            if (sCnt > 0)
            {
                std::cerr << "[xr-symcheck rank " << s.rank
                          << " (slave-owner) <-> peer " << peer
                          << " (master-owner)] sCnt=" << sCnt
                          << " rCnt=" << rCnt
                          << " nProbe=" << nProbe << std::endl;
                int nIter = std::min(nProbe, sCnt);
                for (int k = 0; k < nIter; ++k)
                {
                    int slave_node = h_sendIds[xr.sendOffsets_[pi] + k];
                    int master_ghost_node = h_partner[slave_node];
                    int slave_dof = h_n2d[slave_node];
                    int master_ghost_dof = (master_ghost_node >= 0)
                                           ? h_n2d[master_ghost_node] : -2;
                    std::cerr << "  k=" << k
                              << "  slave_node=" << slave_node
                              << " (dof=" << slave_dof << ")"
                              << "  master_ghost=" << master_ghost_node
                              << " (dof=" << master_ghost_dof << ")"
                              << "  A_local=" << sendVals[k]
                              << "  A_peer=" << peerMasterVals[k]
                              << "  diff=" << (sendVals[k] - peerMasterVals[k])
                              << std::endl;
                }
            }
        }
        MPI_Barrier(xr.comm_);
    }

    // Pressure null-space removal.
    //   Cavity: pin a single owned DOF closest to (xmin, ymin, zmin) and
    //   leave Neumann everywhere else. Works because pressure is free to be
    //   zero anywhere with pure-Dirichlet velocity BCs.
    //   Channel: pin the ENTIRE outflow face (x = xmax) to p = 0 by adding a
    //   per-owned-DOF mask, then turning matrix rows for those DOFs into
    //   identity. This matches the physically correct outflow condition for
    //   channel flow and avoids the single-corner-pin pathology that fought
    //   the natural inflow-to-outflow pressure gradient.
    using BCK = typename NSStepper<KeyType, RealType, ElementTag>::BCKind;
    if (s.bcKind == BCK::Periodic)
    {
        // Periodic: pressure has a 1D constant-mode null space that the solver
        // tolerates and the per-step removeMean call cleans up. No pin, no
        // outflow Dirichlet, no matrix-row enforcement on the pressure matrix.
        s.pressurePinDof  = -1;
        s.pressurePinRank = -1;
        if (s.rank == 0)
            std::cout << "  pressure BC: periodic (no pin; null-space removed each step via removeMean)\n";
    }
    else if (s.bcKind == BCK::Channel)
    {
        s.d_isPressureBdryDof.resize(s.numOwnedDofs);
        thrust::fill(thrust::device_pointer_cast(s.d_isPressureBdryDof.data()),
                     thrust::device_pointer_cast(s.d_isPressureBdryDof.data() + s.numOwnedDofs),
                     uint8_t(0));
        int nBlocks = (s.nodeCount + s.blockSize - 1) / s.blockSize;
        markChannelPressureBCKernel<RealType><<<nBlocks, s.blockSize>>>(
            d_x.data(),
            d_nodeOwnership.data(), s.d_node_to_dof.data(),
            s.d_isPressureBdryDof.data(),
            s.nodeCount, s.xmax, s.bboxEps, s.numOwnedDofs);
        cudaDeviceSynchronize();

        int dofBlocks = (s.numOwnedDofs + s.blockSize - 1) / s.blockSize;
        enforceBcMatrixKernel<RealType><<<dofBlocks, s.blockSize>>>(
            s.d_isPressureBdryDof.data(), s.d_rowPtr.data(), s.d_colInd.data(),
            s.d_diagPtr.data(), s.d_valuesPre.data(), s.numOwnedDofs);
        cudaDeviceSynchronize();

        s.pressurePinDof  = -1;     // disable corner-pin path
        s.pressurePinRank = -1;
        if (s.rank == 0)
            std::cout << "  pressure BC: Dirichlet p=0 on outflow face x=" << s.xmax << "\n";
    }
    else if (s.bcKind == BCK::Pump)
    {
        // Pump: pressure Dirichlet p=0 on the 'out' side-set (outlet face).
        s.d_isPressureBdryDof.resize(s.numOwnedDofs);
        thrust::fill(thrust::device_pointer_cast(s.d_isPressureBdryDof.data()),
                     thrust::device_pointer_cast(s.d_isPressureBdryDof.data() + s.numOwnedDofs),
                     uint8_t(0));
        // Host-side scatter from the outlet local-node list. Owned DOFs only.
        std::vector<uint8_t> hostMask(s.numOwnedDofs, 0);
        // FIX B: per-owned-DOF target pressure for the lift enforce (filled only
        // in the pumpDp>0 branch). pumpDp on inlet, 0 on outlet, 0 elsewhere.
        std::vector<RealType> hostTarget(s.numOwnedDofs, RealType(0));
        std::vector<int> hostNodeToDof(s.nodeCount, -1);
        std::vector<uint8_t> hostOwn(s.nodeCount, 0);
        thrust::copy(thrust::device_pointer_cast(s.d_node_to_dof.data()),
                     thrust::device_pointer_cast(s.d_node_to_dof.data() + s.nodeCount),
                     hostNodeToDof.begin());
        thrust::copy(thrust::device_pointer_cast(d_nodeOwnership.data()),
                     thrust::device_pointer_cast(d_nodeOwnership.data() + s.nodeCount),
                     hostOwn.begin());
        // When the outlet is a VELOCITY-Dirichlet outflow (mass-conserving pump,
        // outletU>0), prescribing p over the WHOLE outlet face too would
        // over-constrain it. The pressure then needs only ONE reference DOF, so
        // mask a single outlet DOF (the first owned one, on the lowest rank that
        // has one). When outletU<=0 (legacy pressure-outlet), mask the whole
        // outlet face as before (natural-Neumann velocity there).
        // FIX B: with a pressure drop the outlet is a pressure-Dirichlet face (p=0)
        // and the inlet a second one (p=pumpDp), so force the whole-face path -- two
        // Dirichlet faces make A nonsingular, no single pin is needed.
        // Average-pressure outlet: the face carries NO pressure-Dirichlet row. Its level comes
        // from the prescribed trace through the boundary flux derivative, and its continuity
        // equations must survive -- replacing them with identity discards the closure being added.
        // d_isPressureBdryDof is the single control point: enforceBcMatrixKernel, the RHS zeroing
        // and the lift all read it, so leaving the outlet unmasked frees all three at once.
        // The level is anchored by the boundary flux derivative (assemble_outlet_pressure_
        // sensitivity_kernel), not by a pin or a mean subtraction. Without that derivative the
        // system would be pure-Neumann and singular, so the two must stay together.
        const bool avgPressureOutlet = (s.outletBeta >= RealType(0));
        bool singlePin = (s.outletU > RealType(0));
        if (s.pumpDp > RealType(0)) singlePin = false;
        // fluxNeumann: NEITHER opening is masked. Both keep their assembled rows and the
        // target flux enters the RHS (S_target = d_femFluxWin/Wout). That leaves the
        // pressure pure-Neumann, so exactly one pin is needed -- and it must sit on an
        // INTERIOR node: a pin on an opening corrupts that face's row (1-element replica).
        if (s.fluxNeumann) singlePin = false;
        int  pinRankLocal = singlePin ? s.numRanks : -1;  // for the global argmin
        size_t ownedOutletCount = 0;
        int firstOutletDof = -1;
        for (int li : s.outletNodes)
        {
            if (li < 0 || (size_t)li >= s.nodeCount) continue;
            if (hostOwn[li] != 1) continue;
            int dof = hostNodeToDof[li];
            if (dof < 0 || dof >= s.numOwnedDofs) continue;
            if (firstOutletDof < 0) firstOutletDof = dof;
            if (!singlePin && !s.fluxNeumann && !avgPressureOutlet)
            {
                hostMask[dof] = 1;
                ++ownedOutletCount;
            }
            // FIX B: outlet target p=0 (explicit for clarity; zero-init already).
            if (s.pumpDp > RealType(0)) hostTarget[dof] = RealType(0);
        }
        // FIX B: also mask the WHOLE inlet face as pressure-Dirichlet (p=pumpDp).
        // enforceBcMatrixKernel makes both faces identity rows -> nonsingular A.
        size_t ownedInletCount = 0;
        if (s.pumpDp > RealType(0))
        {
            for (int li : s.inletNodes)
            {
                if (li < 0 || (size_t)li >= s.nodeCount) continue;
                if (hostOwn[li] != 1) continue;
                int dof = hostNodeToDof[li];
                if (dof < 0 || dof >= s.numOwnedDofs) continue;
                hostMask[dof] = 1; ++ownedInletCount;
                // FIX B: inlet target p=pumpDp (the standing head the lift clamps to).
                hostTarget[dof] = s.pumpDp;
            }
        }
        if (singlePin)
        {
            // Pick the single global pin: lowest rank that owns an outlet DOF.
            int haveOutlet = (firstOutletDof >= 0) ? s.rank : s.numRanks;
            int pinRank = s.numRanks;
            MPI_Allreduce(&haveOutlet, &pinRank, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
            if (s.rank == pinRank && firstOutletDof >= 0)
            {
                hostMask[firstOutletDof] = 1;
                ownedOutletCount = 1;
            }
            (void)pinRankLocal;
        }
        thrust::copy(hostMask.begin(), hostMask.end(),
                     thrust::device_pointer_cast(s.d_isPressureBdryDof.data()));

        // FIX-B open-face node mask: mark EVERY inlet/outlet node (owned AND
        // ghost, by NODE index -- the advection kernel reads q[up] for any node
        // a local element touches). Only when pumpDp>0 (the openings have FREE
        // velocity then); otherwise left empty -> no advection clamp.
        if (s.pumpDp > RealType(0))
        {
            std::vector<uint8_t> hostOpen(s.nodeCount, 0);
            for (int li : s.inletNodes)
                if (li >= 0 && (size_t)li < s.nodeCount) hostOpen[li] = 1;
            for (int li : s.outletNodes)
                if (li >= 0 && (size_t)li < s.nodeCount) hostOpen[li] = 1;
            s.d_isOpenFaceNode.resize(s.nodeCount);
            thrust::copy(hostOpen.begin(), hostOpen.end(),
                         thrust::device_pointer_cast(s.d_isOpenFaceNode.data()));
        }
        // FIX B: stash the per-owned-DOF target so the per-step lift enforce can
        // clamp p^{n+1} to dP/0 at the masked faces. Only the pump pressure-drop
        // path needs it; cavity/channel/TGV leave d_pPhiTargetDof empty.
        if (s.pumpDp > RealType(0))
        {
            s.d_pPhiTargetDof.resize(s.numOwnedDofs);
            cudaMemcpy(s.d_pPhiTargetDof.data(), hostTarget.data(),
                       s.numOwnedDofs * sizeof(RealType), cudaMemcpyHostToDevice);
            // Keep the full-strength target so the per-step ramp scales from the
            // base, not cumulatively (mirrors the inlet-velocity uinfBase ramp).
            s.d_pPhiTargetDofBase = s.d_pPhiTargetDof;
        }

        int dofBlocks = (s.numOwnedDofs + s.blockSize - 1) / s.blockSize;
        enforceBcMatrixKernel<RealType><<<dofBlocks, s.blockSize>>>(
            s.d_isPressureBdryDof.data(), s.d_rowPtr.data(), s.d_colInd.data(),
            s.d_diagPtr.data(), s.d_valuesPre.data(), s.numOwnedDofs);
        cudaDeviceSynchronize();

        s.pressurePinDof  = -1;
        s.pressurePinRank = -1;
        // For the pump single-pin (mass-conserving velocity outlet, no pumpDp),
        // record WHICH owned DOF is the pin and its rank. The mask path above
        // already flagged it, but the assembled-DDT BC enforcement below routes
        // it through enforceBcMatrixKernel, which forces the pin diagonal to 1.0.
        // The DDT operator's native diagonals are ~0.04-0.14, so a diag=1 pin row
        // is 10-25x its neighbors -- exactly the conditioning spike that makes
        // BoomerAMG's PMIS coarsening collapse the V-cycle onto the constant null
        // mode (FlexGMRES then "converges" at x=0 in 2 iters). Tracking the pin
        // DOF here lets the DDT block below restore its native diagonal so AMG
        // sees a uniformly-scaled SPD row, matching the cavity fix.
        // fluxNeumann null-space pin. Pure-Neumann pressure -> phi is fixed only up to a
        // constant, so pin exactly ONE dof, on an INTERIOR node (not on either opening --
        // a pin there corrupts that face's flux row). Lowest rank that owns a candidate
        // wins, so every rank agrees on the single global pin.
        if (s.fluxNeumann)
        {
            std::vector<uint8_t> onOpening(s.nodeCount, 0);
            for (int li : s.inletNodes)  if (li >= 0 && (size_t)li < s.nodeCount) onOpening[li] = 1;
            for (int li : s.outletNodes) if (li >= 0 && (size_t)li < s.nodeCount) onOpening[li] = 1;
            int cand = -1;
            for (size_t li = 0; li < s.nodeCount && cand < 0; ++li)
            {
                if (onOpening[li] || hostOwn[li] != 1) continue;
                int dof = hostNodeToDof[li];
                if (dof >= 0 && dof < s.numOwnedDofs) cand = dof;
            }
            int haveCand = (cand >= 0) ? s.rank : s.numRanks;
            int pinRank  = s.numRanks;
            MPI_Allreduce(&haveCand, &pinRank, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
            s.pressurePinRank = pinRank;
            s.pressurePinDof  = (s.rank == pinRank) ? cand : -1;
            s.pressurePinInteriorDof = s.pressurePinDof;
            if (s.pressurePinDof >= 0) hostMask[s.pressurePinDof] = 1;   // one Dirichlet row
            if (s.rank == 0 && pinRank >= s.numRanks)
                std::cerr << "WARNING: --flux-neumann found no interior pin candidate; the "
                             "pressure system is singular.\n";
        }
        if (singlePin && !(s.pumpDp > RealType(0)))
        {
            int haveOutlet = (firstOutletDof >= 0) ? s.rank : s.numRanks;
            int pinRank = s.numRanks;
            MPI_Allreduce(&haveOutlet, &pinRank, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
            s.pressurePinRank = pinRank;
            s.pressurePinDof  = (s.rank == pinRank) ? firstOutletDof : -1;
        }
        if (s.rank == 0)
        {
            if (s.fluxNeumann)
                std::cout << "  pressure BC (flux-Neumann): openings UNMASKED (assembled rows kept),"
                          << " target flux via S_target; one interior pin"
                          << " (dof=" << s.pressurePinInteriorDof << " on rank "
                          << s.pressurePinRank << ")\n";
            else if (s.pumpDp > RealType(0))
                std::cout << "  pressure BC (FIX B): Dirichlet p=" << s.pumpDp
                          << " on whole inlet side-set, p=0 on whole outlet side-set"
                          << " (" << ownedInletCount << " inlet + " << ownedOutletCount
                          << " outlet masked DOFs on rank 0; two Dirichlet faces -> A nonsingular, no pin)\n";
            else
                std::cout << "  pressure BC: " << (singlePin
                             ? "single p=0 pin (mass-conserving velocity outlet)"
                             : "Dirichlet p=0 on whole outlet side-set")
                          << " (" << ownedOutletCount << " masked DOFs on rank 0)\n";
        }
    }
    else  // Cavity
    {
        cstone::DeviceVector<RealType> d_d2(s.numOwnedDofs, RealType(1e30));
        cstone::DeviceVector<int>      d_dofId(s.numOwnedDofs, -1);
        int nBlocks = (s.nodeCount + s.blockSize - 1) / s.blockSize;
        findPressurePinCandidateKernel<RealType><<<nBlocks, s.blockSize>>>(
            d_x.data(), d_y.data(), d_z.data(),
            d_nodeOwnership.data(), s.d_node_to_dof.data(),
            d_d2.data(), d_dofId.data(),
            s.nodeCount, s.numOwnedDofs,
            s.xmin, s.ymin, s.zmin);
        cudaDeviceSynchronize();

        int localBestDof = -1;
        RealType localBestD2 = RealType(1e30);
        if (s.numOwnedDofs > 0)
        {
            auto dp = thrust::device_pointer_cast(d_d2.data());
            auto minIt = thrust::min_element(thrust::device, dp, dp + s.numOwnedDofs);
            size_t bestIdx = static_cast<size_t>(minIt - dp);
            thrust::copy(thrust::device_pointer_cast(d_d2.data() + bestIdx),
                         thrust::device_pointer_cast(d_d2.data() + bestIdx + 1),
                         &localBestD2);
            thrust::copy(thrust::device_pointer_cast(d_dofId.data() + bestIdx),
                         thrust::device_pointer_cast(d_dofId.data() + bestIdx + 1),
                         &localBestDof);
        }

        struct { double d; int r; } in{static_cast<double>(localBestD2), s.rank}, out{};
        MPI_Allreduce(&in, &out, 1, MPI_DOUBLE_INT, MPI_MINLOC, MPI_COMM_WORLD);
        s.pressurePinRank = out.r;
        s.pressurePinDof  = (s.rank == out.r) ? localBestDof : -1;

        if (s.pressurePinDof >= 0)
        {
            enforcePinRowMatrixKernel<RealType><<<1, 1>>>(
                s.pressurePinDof, s.d_rowPtr.data(), s.d_colInd.data(),
                s.d_diagPtr.data(), s.d_valuesPre.data());
            cudaDeviceSynchronize();
            // CRITICAL for the assembled DDT (Hypre) path: the pin must ALSO be
            // enforced into the assembled DDT matrix d_valuesDDT, else s.AddT
            // stays SINGULAR (SPSD, constant null mode unanchored) and BoomerAMG/
            // FlexGMRES return the null-space solution = 0 -> phi=0 ("converged in
            // 2 iters", x=0). The K-path matrix d_valuesPre was pinned above; the
            // DDT matrix needs the same one-row identity.
            if (s.nnzDDT > 0)
            {
                enforcePinRowKeepDiagKernel<RealType><<<1, 1>>>(
                    s.pressurePinDof, s.d_rowPtrDDT.data(), s.d_colIndDDT.data(),
                    s.d_diagPtrDDT.data(), s.d_valuesDDT.data());
                cudaDeviceSynchronize();
            }
        }

        // SLIVER PIN for the ASSEMBLED operator (Hypre path): the degenerate
        // passage/sliver cells give the assembled DDT near-zero diagonals ->
        // near-zero eigenvalues -> a CONVERGED GMRES+AMG solve returns a
        // physically-huge phi (|phi| ~ 1e6*|b|, observed) that blows up the
        // corrector. Pin every owned row with diag < frac*max_diag to identity
        // (removes the near-zero eigenvalues) and mark it so the RHS is zeroed
        // there. frac default 1e-4 (MARS_DDT_ASM_PIN_FRAC); 0 disables.
        if (s.solverKind == SolverKind::Hypre && s.nnzDDT > 0 && s.numOwnedDofs > 0)
        {
            RealType asmPinFrac = RealType(1e-4);
            if (const char* ev = std::getenv("MARS_DDT_ASM_PIN_FRAC"))
            { double v = std::atof(ev); if (v >= 0) asmPinFrac = RealType(v); }
            // max diagonal of the assembled operator (the bulk scale).
            const int* dpAll = s.d_diagPtrDDT.data();
            const RealType* vAll = s.d_valuesDDT.data();
            RealType maxDiag = mars::transformReduce(thrust::counting_iterator<int>(0),
                thrust::counting_iterator<int>(s.numOwnedDofs),
                [dpAll, vAll] __device__ (int r) -> RealType {
                    int dp = dpAll[r]; return (dp >= 0) ? vAll[dp] : RealType(0);
                }, RealType(0), thrust::maximum<RealType>());
            RealType thresh = asmPinFrac * maxDiag;
            if (thresh > RealType(0))
            {
                cstone::DeviceVector<int> d_pinned(1, 0);
                int dofBlocks = (s.numOwnedDofs + s.blockSize - 1) / s.blockSize;
                pinTinyDiagonalRowsKernel<RealType><<<dofBlocks, s.blockSize>>>(
                    s.d_rowPtrDDT.data(), s.d_colIndDDT.data(), s.d_diagPtrDDT.data(),
                    s.d_valuesDDT.data(), s.d_isPressureBdryDof.data(),
                    thresh, maxDiag, s.numOwnedDofs, d_pinned.data());
                cudaDeviceSynchronize();
                int pinned = 0;
                cudaMemcpy(&pinned, d_pinned.data(), sizeof(int), cudaMemcpyDeviceToHost);
                if (s.rank == 0)
                    std::cout << "  [asm-sliver-pin] pinned " << pinned
                              << " tiny-diag rows (diag < " << std::scientific << thresh
                              << " = " << asmPinFrac << " * max_diag " << maxDiag
                              << ")" << std::defaultfloat << "\n";
            }
        }
        if (s.rank == 0)
        {
            std::cout << "  pressure pin: rank=" << s.pressurePinRank
                      << ", dof=" << ((s.rank == s.pressurePinRank) ? s.pressurePinDof : -1)
                      << " (anchor near corner (" << s.xmin << "," << s.ymin << "," << s.zmin << "))\n";
        }
    }
    pt.lap("pressure BC");

    // Apply the same pressure-Dirichlet identity-row enforcement to the
    // assembled-DDT matrix so its rows for pinned outlet DOFs (and the cavity
    // single-pin) match the rule applyDDTPerNode uses at solve time. Without
    // this, AMG would see inconsistent rows and the preconditioner would
    // misbehave on boundary DOFs.
    // Build the dof->node inverse map + per-NODE pressure-Dirichlet mask
    // (halo-exchanged), used by the symmetric column-zeroing kernel below so
    // EVERY rank zeros its ghost-copy pin/Dirichlet columns. The earlier
    // approach only zeroed columns on the owning rank, leaving non-owning
    // ranks with stale couplings to the pin/mask DOFs -> globally asymmetric
    // matrix -> BoomerAMG produced wildly wrong phi (|gphi|=32 vs expected 5
    // on cube16-cavity at step 1).
    s.d_dofToNode.resize(s.numTotalDofs);
    thrust::fill(thrust::device_pointer_cast(s.d_dofToNode.data()),
                 thrust::device_pointer_cast(s.d_dofToNode.data() + s.numTotalDofs),
                 -1);
    {
        int nodeBlocks = int((s.nodeCount + s.blockSize - 1) / s.blockSize);
        buildDofToNodeKernel<<<nodeBlocks, s.blockSize>>>(
            s.d_node_to_dof.data(), s.d_dofToNode.data(),
            s.numTotalDofs, s.nodeCount);
        cudaDeviceSynchronize();
    }
    s.d_isPressureBdryNode.resize(s.nodeCount);
    thrust::fill(thrust::device_pointer_cast(s.d_isPressureBdryNode.data()),
                 thrust::device_pointer_cast(s.d_isPressureBdryNode.data() + s.nodeCount),
                 uint8_t(0));
    {
        int nodeBlocks = int((s.nodeCount + s.blockSize - 1) / s.blockSize);
        const uint8_t* maskPtr = (s.d_isPressureBdryDof.size() > 0)
                                 ? s.d_isPressureBdryDof.data() : nullptr;
        int pinDofLocal = s.pressurePinDof;  // -1 if this rank doesn't own pin
        buildPressureBdryNodeMaskKernel<RealType><<<nodeBlocks, s.blockSize>>>(
            s.d_node_to_dof.data(), d_nodeOwnership.data(),
            maskPtr, pinDofLocal,
            s.d_isPressureBdryNode.data(), s.nodeCount, s.numOwnedDofs);
        cudaDeviceSynchronize();
    }
    // Forward halo: ghost slots get owner-rank Dirichlet flag. cstone's
    // exchangeNodeHalo is locked to the domain's RealType (double), so we
    // exchange a double proxy then cast back. Proxy values are 0.0/1.0.
    {
        cstone::DeviceVector<RealType> d_maskProxy(s.nodeCount, RealType(0));
        thrust::transform(thrust::device,
                          thrust::device_pointer_cast(s.d_isPressureBdryNode.data()),
                          thrust::device_pointer_cast(s.d_isPressureBdryNode.data() + s.nodeCount),
                          thrust::device_pointer_cast(d_maskProxy.data()),
                          [] __device__ (uint8_t v) -> RealType { return v ? RealType(1) : RealType(0); });
        s.domain.exchangeNodeHalo(d_maskProxy);
        thrust::transform(thrust::device,
                          thrust::device_pointer_cast(d_maskProxy.data()),
                          thrust::device_pointer_cast(d_maskProxy.data() + s.nodeCount),
                          thrust::device_pointer_cast(s.d_isPressureBdryNode.data()),
                          [] __device__ (RealType v) -> uint8_t { return (v > RealType(0.5)) ? uint8_t(1) : uint8_t(0); });
        cudaDeviceSynchronize();
    }

    // These enforce Dirichlet BCs on the ASSEMBLED DDT matrix (s.d_*DDT). Those
    // buffers are built inside the if constexpr(hex)/else if constexpr(tet) DDT
    // block above; nnzDDT==0 for any run without an assembled DDT operator (e.g.
    // the matrix-free-only path) -- skip then, or the kernels dereference a null
    // DDT rowPtr (illegal access). The identity rows written here match the
    // identity-row enforcement applyDDTPerNode does at solve time, which is why
    // MARS_DDT_PROBE_DIFF still matches at pinned/masked rows. The K-path
    // velocity/pressure matrices get their own BC enforcement separately.
    if (s.nnzDDT > 0
        && (s.bcKind == NSStepper<KeyType, RealType, ElementTag>::BCKind::Channel
            || s.bcKind == NSStepper<KeyType, RealType, ElementTag>::BCKind::Pump))
    {
        int dofBlocks = (s.numOwnedDofs + s.blockSize - 1) / s.blockSize;
        // Pump single-pin: capture the pin's NATIVE assembled diagonal BEFORE the
        // whole-face BC kernel overwrites it to 1.0. We restore it after the
        // column kernel so AMG sees a uniformly-scaled SPD pin row (no spike).
        if (s.pressurePinDof >= 0)
        {
            cstone::DeviceVector<RealType> d_pinDiag(1, RealType(0));
            readRowDiagonalKernel<RealType><<<1, 1>>>(
                s.pressurePinDof, s.d_diagPtrDDT.data(),
                s.d_valuesDDT.data(), d_pinDiag.data());
            cudaDeviceSynchronize();
            cudaMemcpy(&s.pinNativeDiagDDT, d_pinDiag.data(),
                       sizeof(RealType), cudaMemcpyDeviceToHost);
        }
        // Row enforcement on the WHOLE-FACE Dirichlet DOFs: zero each row, set
        // diagonal to 1. The pump single-pin DOF (pressurePinDof>=0) must NOT go
        // through this -- enforceBcMatrixKernel forces its diagonal to 1.0 while
        // the DDT operator's native diagonals are ~0.04-0.14, and that single
        // 10-25x diagonal spike is what makes BoomerAMG's PMIS coarsening collapse
        // the V-cycle onto the constant null mode (FlexGMRES then "converges" at
        // x=0 in 2 iters). For the pin we instead use enforcePinRowKeepDiagKernel
        // below, which zeros the off-diagonals but KEEPS the native diagonal so
        // AMG sees a uniformly-scaled SPD row -- the same cure the cavity pin uses.
        // Whole-face Dirichlet (channel, pumpDp>0) is fine with diag=1: many
        // boundary rows carry the boundary mass, so a per-row spike is negligible.
        enforceBcMatrixKernel<RealType><<<dofBlocks, s.blockSize>>>(
            s.d_isPressureBdryDof.data(), s.d_rowPtrDDT.data(), s.d_colIndDDT.data(),
            s.d_diagPtrDDT.data(), s.d_valuesDDT.data(), s.numOwnedDofs);
        // Symmetric column enforcement using per-NODE mask -- works on EVERY
        // rank (including ghost-copies of Dirichlet nodes). This zeros A[r,pin]
        // in every neighbor row, which is exactly the symmetric pin AMG wants.
        enforceBcColMatrixKernelByNode<RealType><<<dofBlocks, s.blockSize>>>(
            s.d_isPressureBdryNode.data(),
            s.d_node_to_dof.data(), s.d_dofToNode.data(), s.numTotalDofs,
            s.d_rowPtrDDT.data(), s.d_colIndDDT.data(),
            s.d_valuesDDT.data(), s.numOwnedDofs);
        cudaDeviceSynchronize();
        // PUMP SINGLE-PIN ONLY: the row kernel already zeroed the pin's
        // off-diagonals and set its diagonal to 1.0; the column kernel zeroed
        // A[r,pin] in every neighbor (symmetric pin). The only thing left wrong
        // is the diag=1 spike, so write the native diagonal value back. The
        // native value was clobbered by enforceBcMatrixKernel, which is why we
        // captured s.pinNativeDiagDDT BEFORE the block. Guarded on >0 so a
        // missing/non-positive native diagonal leaves the safe diag=1 in place.
        if (s.pressurePinDof >= 0 && s.pinNativeDiagDDT > RealType(0))
        {
            setRowDiagonalKernel<RealType><<<1, 1>>>(
                s.pressurePinDof, s.d_diagPtrDDT.data(),
                s.d_valuesDDT.data(), s.pinNativeDiagDDT);
            cudaDeviceSynchronize();
        }
    }
    else if (s.nnzDDT > 0
             && s.bcKind == NSStepper<KeyType, RealType, ElementTag>::BCKind::Cavity
             && s.pressurePinDof >= 0)
    {
        // Row enforcement on pin row, KEEPING the assembled diagonal magnitude
        // (not forcing it to 1). The DDT operator's diagonal range is ~0.04 to
        // 0.14; a pin row with diag=1 is 10-25x its neighbors, which CG
        // tolerates but BoomerAMG's coarsening does not -- Hypre setup returns
        // generic error 1 on that conditioning spike. Preserving the native
        // diagonal removes the spike so AMG sees a uniformly-scaled SPD row.
        enforcePinRowKeepDiagKernel<RealType><<<1, 1>>>(
            s.pressurePinDof, s.d_rowPtrDDT.data(), s.d_colIndDDT.data(),
            s.d_diagPtrDDT.data(), s.d_valuesDDT.data());
    }

    // Same pin/Dirichlet enforcement on the assembled FemGram (A_fem) so the
    // pure-Neumann pump operator is nonsingular -- identical treatment to AddT
    // above (A_fem and AddT are both SPD Gram forms with the constant null mode).
    // Reuses the per-NODE Dirichlet mask + dof->node map already built for AddT.
    if (s.nnzFemGram > 0
        && (s.bcKind == NSStepper<KeyType, RealType, ElementTag>::BCKind::Channel
            || s.bcKind == NSStepper<KeyType, RealType, ElementTag>::BCKind::Pump))
    {
        int dofBlocks = (s.numOwnedDofs + s.blockSize - 1) / s.blockSize;
        if (s.pressurePinDof >= 0)
        {
            cstone::DeviceVector<RealType> d_pinDiag(1, RealType(0));
            readRowDiagonalKernel<RealType><<<1, 1>>>(
                s.pressurePinDof, s.d_diagPtrFemGram.data(),
                s.d_valuesFemGram.data(), d_pinDiag.data());
            cudaDeviceSynchronize();
            cudaMemcpy(&s.pinNativeDiagFemGram, d_pinDiag.data(),
                       sizeof(RealType), cudaMemcpyDeviceToHost);
        }
        enforceBcMatrixKernel<RealType><<<dofBlocks, s.blockSize>>>(
            s.d_isPressureBdryDof.data(), s.d_rowPtrFemGram.data(), s.d_colIndFemGram.data(),
            s.d_diagPtrFemGram.data(), s.d_valuesFemGram.data(), s.numOwnedDofs);
        enforceBcColMatrixKernelByNode<RealType><<<dofBlocks, s.blockSize>>>(
            s.d_isPressureBdryNode.data(),
            s.d_node_to_dof.data(), s.d_dofToNode.data(), s.numTotalDofs,
            s.d_rowPtrFemGram.data(), s.d_colIndFemGram.data(),
            s.d_valuesFemGram.data(), s.numOwnedDofs);
        cudaDeviceSynchronize();
        if (s.pressurePinDof >= 0 && s.pinNativeDiagFemGram > RealType(0))
        {
            setRowDiagonalKernel<RealType><<<1, 1>>>(
                s.pressurePinDof, s.d_diagPtrFemGram.data(),
                s.d_valuesFemGram.data(), s.pinNativeDiagFemGram);
            cudaDeviceSynchronize();
        }
    }
    else if (s.nnzFemGram > 0
             && s.bcKind == NSStepper<KeyType, RealType, ElementTag>::BCKind::Cavity
             && s.pressurePinDof >= 0)
    {
        enforcePinRowKeepDiagKernel<RealType><<<1, 1>>>(
            s.pressurePinDof, s.d_rowPtrFemGram.data(), s.d_colIndFemGram.data(),
            s.d_diagPtrFemGram.data(), s.d_valuesFemGram.data());
    }

    // SYMMETRIC (Jacobi) DIAGONAL SCALING of the assembled, fully-pinned A_fem.
    // A_fem = D_gal M_lumped^-1 D_gal^T inherits a near-zero eigenvalue from the
    // lumped-mass diagonal spread on the big/non-uniform mesh (variable cell
    // volumes -> variable mass -> variable operator diagonal), so the raw operator
    // is near-singular (minDiag/sum|offdiag|~0.02) and BoomerAMG returns a
    // non-physical |x|~1e6 that blows up the corrector. We solve the equivalent
    // scaled system A_hat y = b_hat with A_hat = D^-1/2 A_fem D^-1/2 (unit
    // diagonal -> condition number set by the stencil, not the mass-scale spread)
    // and recover the TRUE x = D^-1/2 y. The solution is mathematically identical
    // (A_fem x = D^1/2 A_hat D^1/2 D^-1/2 y = D^1/2 b_hat = b); A_hat is just
    // AMG-conditionable. Build D^-1/2 (per owned DOF) ONCE here, scale the CSR in
    // place, then the per-step solve scales b and un-scales the solution.
    // MARS_FEMGRAM_NOSCALE=1 disables it (solve raw A_fem) for A/B.
    //
    // Scaling is REQUIRED for the K-precond path too: raw A_fem is near-singular
    // (the lumped-mass eigenvalue, minDiag/sum|offdiag|~0.02) and GMRES stalls on
    // it even with a good preconditioner (|x|~1e6, never converges). So we keep
    // scaling A_fem AND scale K by the SAME D^-1/2 (built into ApreScaled below)
    // so the preconditioner stays consistent with the scaled operator.
    const bool kPrecondOn =
        (std::getenv("MARS_FEMGRAM_KPRECOND") == nullptr)
        || (std::string(std::getenv("MARS_FEMGRAM_KPRECOND")) != "0");
    if (s.nnzFemGram > 0 && s.numOwnedDofs > 0
        && std::getenv("MARS_FEMGRAM_NOSCALE") == nullptr)
    {
        int dofBlocks = (s.numOwnedDofs + s.blockSize - 1) / s.blockSize;
        s.d_femGramInvSqrtDiag.resize(s.numOwnedDofs);
        buildInvSqrtDiagKernel<RealType><<<dofBlocks, s.blockSize>>>(
            s.d_diagPtrFemGram.data(), s.d_valuesFemGram.data(),
            s.d_femGramInvSqrtDiag.data(), s.numOwnedDofs);
        cudaDeviceSynchronize();

        // Per-NODE invSqrt so a CSR column referencing a GHOST DOF reads its
        // OWNER's factor. On 1 rank all columns are owned so this degenerates to
        // the per-DOF array; on >1 rank exchangeNodeHalo publishes owner values
        // to ghost slots, exactly like the per-node Dirichlet mask used for the
        // symmetric column-zero (enforceBcColMatrixKernelByNode).
        cstone::DeviceVector<RealType> d_invSqrtNode(s.nodeCount, RealType(1));
        int nodeBlocks = (s.nodeCount + s.blockSize - 1) / s.blockSize;
        scatterInvSqrtToNodeKernel<RealType><<<nodeBlocks, s.blockSize>>>(
            s.d_femGramInvSqrtDiag.data(), s.d_node_to_dof.data(),
            d_nodeOwnership.data(), d_invSqrtNode.data(),
            s.nodeCount, s.numOwnedDofs);
        cudaDeviceSynchronize();
        if (s.numRanks > 1)
            s.domain.exchangeNodeHalo(d_invSqrtNode);

        // dofToNode must exist (built upstream for the column-zero). Guard so a
        // refactor that moves this ahead of the build doesn't silently mis-scale.
        if (s.d_dofToNode.size() != static_cast<size_t>(s.numTotalDofs))
        {
            if (s.rank == 0)
                std::cout << "[FemGram-scale] WARNING: d_dofToNode unsized; column "
                             "invSqrt would default to 1 (incorrect on multi-rank). "
                             "Skipping scaling.\n";
            s.d_femGramInvSqrtDiag.resize(0);
        }
        else
        {
            scaleFemGramSymmetricKernel<RealType><<<dofBlocks, s.blockSize>>>(
                s.d_femGramInvSqrtDiag.data(), d_invSqrtNode.data(),
                s.d_dofToNode.data(), s.numTotalDofs,
                s.d_rowPtrFemGram.data(), s.d_colIndFemGram.data(),
                s.d_valuesFemGram.data(), s.numOwnedDofs);
            cudaDeviceSynchronize();

            // Post-scale health: diag must be ~1 everywhere and minDiag/sum|offdiag|
            // ~1 on BOTH meshes (was 0.02 on the big mesh). Mirrors the assembly
            // [FemGram-health] check but on the SCALED CSR.
            if (s.rank == 0)
            {
                std::vector<int> hRowPtr(s.numOwnedDofs + 1);
                cudaMemcpy(hRowPtr.data(), s.d_rowPtrFemGram.data(),
                           (s.numOwnedDofs + 1) * sizeof(int), cudaMemcpyDeviceToHost);
                std::vector<int> hColInd(hRowPtr[s.numOwnedDofs]);
                std::vector<RealType> hVals(hRowPtr[s.numOwnedDofs]);
                cudaMemcpy(hColInd.data(), s.d_colIndFemGram.data(),
                           hRowPtr[s.numOwnedDofs] * sizeof(int), cudaMemcpyDeviceToHost);
                cudaMemcpy(hVals.data(), s.d_valuesFemGram.data(),
                           hRowPtr[s.numOwnedDofs] * sizeof(RealType), cudaMemcpyDeviceToHost);
                RealType minDiag = 1e30, maxDiag = -1e30, minDomRatio = 1e30;
                for (int r = 0; r < s.numOwnedDofs; ++r)
                {
                    int rs = hRowPtr[r], re = hRowPtr[r + 1];
                    if (re == rs) continue;
                    int diagIdx = -1; RealType offAbs = 0;
                    for (int k = rs; k < re; ++k)
                    {
                        if (hColInd[k] == r) diagIdx = k;
                        else                 offAbs += std::fabs(hVals[k]);
                    }
                    if (diagIdx < 0) continue;
                    RealType d = hVals[diagIdx];
                    if (d < minDiag) minDiag = d;
                    if (d > maxDiag) maxDiag = d;
                    if (d > RealType(0) && offAbs > RealType(0))
                    {
                        RealType ratio = d / offAbs;
                        if (ratio < minDomRatio) minDomRatio = ratio;
                    }
                }
                std::cout << "  [FemGram-health] AFTER symmetric-Jacobi scaling:"
                          << " diag range=[" << minDiag << ", " << maxDiag << "] (~1 each)"
                          << " minDiag/sum|offdiag|=" << minDomRatio
                          << " (~1 healthy; was ~0.02 on the big mesh)\n";
            }

            // Build the scaled K preconditioner: copy K's values (d_valuesPre)
            // and scale by the SAME A_fem-derived D^-1/2 (invSqrtDiag rows,
            // invSqrtNode cols). K shares Apre's sparsity (d_rowPtr/d_colInd) and
            // the same DOF numbering as A_fem, so the identical factors apply.
            // This makes ApreScaled = D^-1/2 K D^-1/2 a consistent preconditioner
            // for the scaled operator A_hat = D^-1/2 A_fem D^-1/2.
            if (kPrecondOn && s.nnz > 0)
            {
                s.d_valuesPreScaled.resize(s.nnz);
                thrust::copy(thrust::device_pointer_cast(s.d_valuesPre.data()),
                             thrust::device_pointer_cast(s.d_valuesPre.data() + s.nnz),
                             thrust::device_pointer_cast(s.d_valuesPreScaled.data()));
                scaleFemGramSymmetricKernel<RealType><<<dofBlocks, s.blockSize>>>(
                    s.d_femGramInvSqrtDiag.data(), d_invSqrtNode.data(),
                    s.d_dofToNode.data(), s.numTotalDofs,
                    s.d_rowPtr.data(), s.d_colInd.data(),
                    s.d_valuesPreScaled.data(), s.numOwnedDofs);
                cudaDeviceSynchronize();
                wrapIntoSparseMatrix<RealType>(
                    s.ApreScaled, s.numOwnedDofs, s.numTotalDofs, s.nnz,
                    s.d_rowPtr.data(), s.d_colInd.data(), s.d_valuesPreScaled.data());
                if (s.rank == 0)
                    std::cout << "  [FemGram-Kprecond] built D^-1/2 K D^-1/2 "
                                 "preconditioner (scaled K, " << s.nnz << " nnz)\n";
            }
        }
        pt.lap("FemGram symmetric-Jacobi scaling");
    }
    else if (s.nnzFemGram > 0 && s.rank == 0)
    {
        std::cout << "  [FemGram-scale] DISABLED (MARS_FEMGRAM_NOSCALE) -- solving raw A_fem\n";
    }

    // Cavity DDT: column-clear stays disabled. A symmetric col-clear changed
    // neighboring rows' row-sum from ~0 to ~|A[r,pin]|, breaking AMG's
    // strength-of-connection metric (earlier attempt -> Hypre setup error 1).
    // K-path doesn't col-clear for cavity and works fine; matching that
    // asymmetric-pin treatment for DDT-cavity, now with a scale-matched pin
    // diagonal so AMG can coarsen the resulting SPD row uniformly. For
    // channel/pump the col-clear above is kept since those have an entire
    // Dirichlet face, not a single pin, and the row-sum drift is negligible
    // relative to the boundary mass.

    // Bochev-Dohrmann polynomial pressure projection stabilization. Added to
    // the assembled K-path pressure matrix (d_valuesPre, full 27-NNZ
    // sparsity). The DDT pressure solve also needs BD; we apply it
    // matrix-free in applyDDTPerNode() to avoid the sparsity mismatch (DDT
    // uses graph sparsity with only 7 NNZ/row, which cannot hold all 28
    // distinct corner-pair contributions per Q1 hex element).
    //
    // Q1-Q1 equal-order CG-FEM is LBB-unstable without BD on periodic
    // domains: the pressure checkerboard mode is unconstrained, grad(p)
    // explodes via predictor feedback, simulation blows up around step 30
    // regardless of dt or Re. BD adds the element-local symmetric PSD term
    //   S^e_ij = tau * V_e * (delta_ij/8 - 1/64)
    // which has row sum zero (kills constant pressure) and removes the
    // checkerboard null-space. Applied AFTER pin/outflow enforcement so
    // identity rows are preserved (BD is only enabled when bcKind == Periodic,
    // which has no pin and no outflow Dirichlet, so this ordering is moot in
    // practice but the assert is cheap).
    if (s.stabBochevDohrmann)
    {
        RealType tau = s.stabPressureTau;
        if (tau <= 0)
        {
            RealType bx = std::max(RealType(1e-30), s.xmax - s.xmin);
            RealType by = std::max(RealType(1e-30), s.ymax - s.ymin);
            RealType bz = std::max(RealType(1e-30), s.zmax - s.zmin);
            RealType h = std::cbrt((bx * by * bz) /
                                   RealType(std::max<size_t>(1, s.elementCount)));
            // Lumped-mass BD over-stabilizes by ~27x on the checkerboard mode
            // vs the consistent form (verified numerically: scratch/verify_bd.py).
            // Scale tau by 1/8 so we land between the Frobenius-match (~1/5)
            // and the eigenvalue-match (~1/3 to 1/27). Conservative but
            // physically sensible: kills the spurious mode strongly without
            // over-damping resolved pressure structures.
            tau = h * h / RealType(8);
        }
        addBochevDohrmannStab<KeyType, RealType, ElementTag>(s, tau);
        if (s.rank == 0)
            std::cout << "  pressure stabilization: Bochev-Dohrmann polynomial projection (K-path matrix + DDT matrix-free), tau=" << tau << "\n";
        pt.lap("BD pressure stabilization");
    }

    // Cache the DDT diagonal (BC-modified, post-shift) for use as the Jacobi
    // preconditioner in solvePressureDDT. Single O(numOwnedDofs) kernel; the
    // diagonal stays valid for the whole run because BC enforcement and the
    // optional shift are setup-time-only modifications of s.d_valuesDDT.
    // Note: BD-periodic adds matrix-free terms inside applyDDTPerNode that are
    // NOT reflected in s.d_valuesDDT, so this cached diagonal will be slightly
    // off the actual operator diagonal on periodic runs. Acceptable: Jacobi
    // is a preconditioner, not the exact inverse; a small mismatch only slows
    // convergence, not correctness.
    if (s.numOwnedDofs > 0 && s.nnzDDT > 0)
    {
        s.d_diagDDT.resize(s.numOwnedDofs);
        int dofBlocks = (s.numOwnedDofs + s.blockSize - 1) / s.blockSize;
        extractDiagByDiagPtrKernel<RealType><<<dofBlocks, s.blockSize>>>(
            s.d_diagPtrDDT.data(), s.d_valuesDDT.data(),
            s.d_diagDDT.data(), s.numOwnedDofs);
        cudaDeviceSynchronize();
        // Cavity-only override: the cavity pin is enforced in the matrix-free
        // applyDDTPerNode as an identity row (out[pin]=phi[pin], effective
        // diag=1.0), but the assembled s.d_valuesDDT keeps the pin's native
        // diagonal (~0.04-0.14) via enforcePinRowKeepDiagKernel. Without this
        // override the Jacobi step would compute z[pin] = r[pin]/0.04 = ~25x
        // amplification at the pin DOF every iter -- biasing the global
        // search direction and producing the |gphi|~5x divergence injection
        // observed earlier in this session before the loop-bound fix landed.
        // Whole-FACE Dirichlet (channel, pumpDp>0) gets diag=1 from
        // enforceBcMatrixKernel so it needs no override. The pump SINGLE-PIN now
        // keeps its native diagonal in s.d_valuesDDT (the AMG-spike fix above), so
        // it ALSO needs the diag=1 override here -- the matrix-free applyDDTPerNode
        // treats the pin as an identity row (effective diag=1), and an un-overridden
        // ~0.04 would amplify r[pin] by ~25x in the Jacobi step. Both the cavity
        // pin and the pump single-pin are flagged by pressurePinDof>=0.
        // Predicted Jacobi-PCG pump iter count: ~400-700 to 1e-8.
        if (s.pressurePinDof >= 0)
        {
            RealType one = RealType(1);
            cudaMemcpy(s.d_diagDDT.data() + s.pressurePinDof, &one,
                       sizeof(RealType), cudaMemcpyHostToDevice);
        }
    }
    else if (s.numOwnedDofs > 0 && s.pressureSolve == PressureSolveKind::DDT
             && std::is_same_v<ElementTag, TetTag>)
    {
        // Tet has no assembled DDT matrix (nnzDDT==0), so build the Jacobi
        // diagonal matrix-free from the SCS area vectors + node lumped mass,
        // matching the matrix-free applyDDTPerNode operator. Without this the
        // tet DDT CG runs unpreconditioned and stalls at the iter cap.
        //
        // HARD DEPENDENCY: this build reads s.d_areaVec_{x,y,z} (filled by
        // precomputeTetAreaVectors) and s.d_massNode (filled by the lumped-
        // mass step). Both run earlier in setupNSStepper, so they are populated
        // here. If a future refactor moves this block ahead of either, the
        // accumulator comes back all-zero -> floored to a constant 1.0 -> the
        // Jacobi preconditioner becomes a no-op (useJacobi stays true but CG
        // runs effectively un-preconditioned). Catch that at the source.
        if (s.d_areaVec_x.size() != s.elementCount * ElemTraits<ElementTag>::ScsPerElem
            || s.d_massNode.size() != s.nodeCount)
        {
            if (s.rank == 0)
                std::cout << "[cg-ddt] WARNING: tet DDT diagonal build ran before its "
                             "inputs were ready (areaVec/massNode unsized) -> Jacobi "
                             "preconditioner will be a useless constant. Move this block "
                             "AFTER the area-vector + lumped-mass steps.\n";
        }
        s.d_diagDDT.resize(s.numOwnedDofs);
        thrust::fill(thrust::device_pointer_cast(s.d_diagDDT.data()),
                     thrust::device_pointer_cast(s.d_diagDDT.data() + s.numOwnedDofs),
                     RealType(0));
        cstone::DeviceVector<RealType> d_diagAccNode(s.nodeCount, RealType(0));

        auto cp = connPtrs<ElementTag, KeyType>(d_conn);
        const KeyType* c0 = cp[0]; const KeyType* c1 = cp[1];
        const KeyType* c2 = cp[2]; const KeyType* c3 = cp[3];
        const size_t startElem = s.domain.startIndex();
        const size_t numLocal  = s.domain.localElementCount();
        const int eBlocks = numLocal > 0 ? int((numLocal + s.blockSize - 1) / s.blockSize) : 0;
        if (eBlocks > 0)
        {
            computeTetDDTDiagonalKernel<KeyType, RealType, ElementTag><<<eBlocks, s.blockSize>>>(
                c0, c1, c2, c3, nullptr, nullptr, nullptr, nullptr,
                s.d_areaVec_x.data(), s.d_areaVec_y.data(), s.d_areaVec_z.data(),
                s.d_massNode.data(), d_diagAccNode.data(), startElem, numLocal);
            cudaDeviceSynchronize();
            // PSPG diagonal: the matrix-free solve runs (A + tau*L) when usePSPG,
            // so the Jacobi diagonal must include tau*L's diagonal or the
            // preconditioner no longer matches the operator and CG stalls (the
            // mismatch grows with tau). Add tau*Vol*|dNdx_i|^2 per node into the
            // SAME accumulator, BEFORE the reverse-halo/periodic fold below, so it
            // sums across rank/periodic incidence exactly as the operator does.
            if constexpr (std::is_same_v<ElementTag, TetTag>)
            if (s.usePSPG)
            {
                RealType tauL = (s.pspgTau > RealType(0)) ? s.pspgTau : s.pspgTauAuto;
                if (tauL > RealType(0))
                {
                    computeTetPSPGDiagonalKernel<KeyType, RealType><<<eBlocks, s.blockSize>>>(
                        c0, c1, c2, c3,
                        s.domain.getNodeX().data(), s.domain.getNodeY().data(), s.domain.getNodeZ().data(),
                        tauL, d_diagAccNode.data(), startElem, numLocal);
                    cudaDeviceSynchronize();
                }
            }
        }
        // Sum cross-rank / periodic incident-face contributions exactly as the
        // operator does for its accumulators.
        s.domain.reverseExchangeNodeHaloAdd(d_diagAccNode);
        maybePeriodicSum<KeyType, RealType, ElementTag>(s, d_diagAccNode);

        int nodeBlocks = (s.nodeCount + s.blockSize - 1) / s.blockSize;
        gatherTetDDTDiagToDofKernel<RealType><<<nodeBlocks, s.blockSize>>>(
            d_diagAccNode.data(), s.d_node_to_dof.data(), d_nodeOwnership.data(),
            s.d_diagDDT.data(), s.nodeCount, s.numOwnedDofs);
        cudaDeviceSynchronize();
        // Floor any zero/negative diagonal so the Jacobi 1/diag step is safe.
        thrust::transform(thrust::device,
            thrust::device_pointer_cast(s.d_diagDDT.data()),
            thrust::device_pointer_cast(s.d_diagDDT.data() + s.numOwnedDofs),
            thrust::device_pointer_cast(s.d_diagDDT.data()),
            [] __device__ (RealType d) { return (d > RealType(1e-30)) ? d : RealType(1); });
    }

    // Shared clipped-Jacobi epsilon floor (runs for whichever path filled
    // d_diagDDT -- hex assembled or tet matrix-free). Wing meshes with
    // anisotropic boundary-layer cells have a diag spread of 5+ orders of
    // magnitude; without a floor the Jacobi step amplifies tiny-diag rows by
    // ~1/diag, biasing the CG search direction. The floor caps amplification
    // at 1/eps. 1e-3 fraction is the PETSc/Hypre default; env override
    // MARS_DDT_JACOBI_CLIP_FRAC=F sets eps = F * max(diag).
    if (s.d_diagDDT.size() == static_cast<size_t>(s.numOwnedDofs) && s.numOwnedDofs > 0)
    {
        RealType localMax = mars::reduce(
            thrust::device_pointer_cast(s.d_diagDDT.data()),
            thrust::device_pointer_cast(s.d_diagDDT.data() + s.numOwnedDofs),
            RealType(0), thrust::maximum<RealType>());
        RealType globalMax = localMax;
        if (s.numRanks > 1)
        {
            MPI_Datatype mpiR = std::is_same<RealType, double>::value
                                ? MPI_DOUBLE : MPI_FLOAT;
            MPI_Allreduce(&localMax, &globalMax, 1, mpiR, MPI_MAX, MPI_COMM_WORLD);
        }
        RealType frac = RealType(1e-3);
        const char* ev = std::getenv("MARS_DDT_JACOBI_CLIP_FRAC");
        if (ev) { double v = std::atof(ev); if (v > 0) frac = RealType(v); }
        s.diagDDTEpsClip = frac * globalMax;
        if (s.rank == 0)
        {
            auto oldFlags = std::cout.flags();
            std::cout << std::scientific << std::setprecision(4)
                      << "  [DDT-jacobi-clip] eps = " << s.diagDDTEpsClip
                      << " (= " << frac << " * max_diag " << globalMax
                      << "; floors tiny boundary-layer diagonals)\n";
            std::cout.flags(oldFlags);
        }

        // SLIVER PIN: a near-degenerate tet gives a DDT diagonal ~9 OOM below the
        // bulk (1e-12 vs 6e-3), which the Jacobi-PCG cannot solve (cg_p=-2). The
        // identity-safe fix is to PIN those rows to p=0 via the existing pressure
        // mask (the operator forces out[i]=phi[i], the RHS forces b[i]=0) -- one
        // removed equation, div-safe, exactly like the outflow/pin DOFs. Mask any
        // owned DOF with diag < MARS_SLIVER_PIN_FRAC * globalMax (default 1e-6).
        // This makes the pressure system solvable so the real physics (and PSPG)
        // become readable. Off (frac<=0) restores the old behaviour.
        //
        // ONLY for the matrix-free Jacobi-CG path. The Hypre/assembled path uses
        // BoomerAMG, which handles the conditioning WITHOUT pinning -- and worse,
        // this pin reads the matrix-free d_diagDDT (whose tiny entries get floored
        // to 1 -> globalMax=1 -> 1e-6 threshold pins ~all sliver-ish rows, ~220k
        // DOFs), which would zero most of the RHS via enforcePressureBcRhsKernel
        // and give phi=0 (no flow). So skip the pin entirely when solving with Hypre.
        if (s.solverKind != SolverKind::Hypre
            && s.d_isPressureBdryDof.size() == static_cast<size_t>(s.numOwnedDofs))
        {
            RealType pinFrac = RealType(1e-6);
            const char* evS = std::getenv("MARS_SLIVER_PIN_FRAC");
            if (evS) { double v = std::atof(evS); if (v >= 0) pinFrac = RealType(v); }
            RealType pinThresh = pinFrac * globalMax;
            if (pinThresh > RealType(0))
            {
                const RealType* diagP = s.d_diagDDT.data();
                uint8_t* maskP = s.d_isPressureBdryDof.data();
                int nOwn = s.numOwnedDofs;
                long long pinned = mars::transformReduce(thrust::counting_iterator<int>(0), thrust::counting_iterator<int>(nOwn),
                    [diagP, maskP, pinThresh] __device__ (int dof) -> long long {
                        if (diagP[dof] < pinThresh) { maskP[dof] = 1; return 1LL; }
                        return 0LL;
                    }, 0LL, thrust::plus<long long>());
                long long gPinned = pinned;
                if (s.numRanks > 1)
                    MPI_Allreduce(&pinned, &gPinned, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
                if (s.rank == 0)
                    std::cout << "  [sliver-pin] pinned " << gPinned
                              << " degenerate DOF(s) with diag < " << std::scientific << pinThresh
                              << " (= " << pinFrac << " * max_diag)" << std::defaultfloat << "\n";
            }
        }

        // NOTE: the sliver-cell regularization is now done UPSTREAM as a MASS floor
        // (see [mass-floor] where d_massNode is built). That is identity-safe because
        // operator AND corrector share M^-1. An operator-diagonal floor here would
        // break div(u^{n+1})=0 (only the operator sees it) -> smooth blowup; removed.
    }
    pt.lap("DDT diagonal cache (for Jacobi PCG)");

    // Wrap into SparseMatrix for the solvers. Avel and Apre share K's 27-NNZ
    // layout; AddT uses its own reduced 7-NNZ layout (rowPtrDDT/colIndDDT).
    // Avel_bdf2 (when present) uses the SAME row layout as Avel but with the
    // 3M/(2 dt) mass coefficient instead of M/dt; used from step 1 of BDF2.
    wrapIntoSparseMatrix<RealType>(s.Avel, s.numOwnedDofs, s.numTotalDofs, s.nnz,
                                   s.d_rowPtr.data(), s.d_colInd.data(), s.d_valuesVel.data());
    if (s.useBdf2 && s.d_valuesVel_bdf2.size() > 0)
    {
        wrapIntoSparseMatrix<RealType>(s.Avel_bdf2, s.numOwnedDofs, s.numTotalDofs, s.nnz,
                                       s.d_rowPtr.data(), s.d_colInd.data(), s.d_valuesVel_bdf2.data());
    }
    setupSlipWalls(s);
    // Semi-implicit advection snapshots the WRAPPED values, not d_valuesVel:
    // wrapIntoSparseMatrix copies into the matrix's own storage, so Avel is the
    // buffer the solver actually reads and the only one worth restoring.
    if (s.implicitAdvection)
    {
        s.d_velBase.resize(s.nnz);
        thrust::copy(thrust::device,
                     thrust::device_pointer_cast(s.Avel.valuesPtr()),
                     thrust::device_pointer_cast(s.Avel.valuesPtr() + s.nnz),
                     thrust::device_pointer_cast(s.d_velBase.data()));
        if (s.useBdf2 && s.d_valuesVel_bdf2.size() > 0)
        {
            s.d_velBaseBdf2.resize(s.nnz);
            thrust::copy(thrust::device,
                         thrust::device_pointer_cast(s.Avel_bdf2.valuesPtr()),
                         thrust::device_pointer_cast(s.Avel_bdf2.valuesPtr() + s.nnz),
                         thrust::device_pointer_cast(s.d_velBaseBdf2.data()));
        }
        s.velBaseDt = dt;
        cudaDeviceSynchronize();
        pt.lap("implicit-advection velocity-matrix base snapshot");
    }
    wrapIntoSparseMatrix<RealType>(s.Apre, s.numOwnedDofs, s.numTotalDofs, s.nnz,
                                   s.d_rowPtr.data(), s.d_colInd.data(), s.d_valuesPre.data());
    // AddT exists when the DDT operator was assembled (hex OR tet now). If the
    // assembly was skipped (nnzDDT==0) the d_*DDT buffers are null/empty --
    // wrapping them would cudaMemcpy a null pointer (poisoned context), so guard.
    if (s.nnzDDT > 0)
        wrapIntoSparseMatrix<RealType>(s.AddT, s.numOwnedDofs, s.numTotalDofs, s.nnzDDT,
                                       s.d_rowPtrDDT.data(), s.d_colIndDDT.data(), s.d_valuesDDT.data());
    // A_fem (D_fem M^-1 D_fem^T) for the --pressure-k FEM projection: solved
    // INSTEAD of Apre (K) when useFemProjection, so the K-path corrector
    // (M^-1 D_fem^T) becomes the exact adjoint and div(u^{n+1})=0 holds.
    if (s.nnzFemGram > 0)
        wrapIntoSparseMatrix<RealType>(s.AFemGram, s.numOwnedDofs, s.numTotalDofs, s.nnzFemGram,
                                       s.d_rowPtrFemGram.data(), s.d_colIndFemGram.data(),
                                       s.d_valuesFemGram.data());
    pt.lap("SparseMatrix wrap (vel+pre+ddt)");

    // Optional diagnostic: env MARS_DDT_PROBE_DIFF=1 enables a one-shot
    // probe-and-compare check at setup time. For a few owned DOFs k, set
    // phi = e_k, apply BOTH the matrix-free applyDDTPerNode AND a manual
    // CSR SpMV of the assembled s.AddT, gather both back to per-DOF, and
    // print row-by-row diffs for the worst entries. If the assembled matrix
    // is bit-correct, all diffs print as ~1e-15; if it's wrong, we see
    // exactly which rows and how much. Used to debug the node-driven
    // assembler vs matrix-free identity.
    //
    // Runs for BOTH hex and tet now: applyDDTPerNode is templated and the
    // assembled DDT CSR (s.d_rowPtrDDT etc.) is built in both the hex and tet
    // branches above. The probe gathers e_k through the matrix-free operator
    // and the assembled SpMV and prints the worst per-row diff -- a clean
    // (~1e-12) result proves A_assembled == A_matrixfree for that element type.
    // TET CAVEAT: when s.usePSPG is on, the matrix-free applyDDTPerNode adds
    // tau*L (applyPSPGLaplacianTetKernel) which is NOT in the assembled A, so
    // the probe would show a spurious diff. Skip+warn in that case; run the
    // probe with PSPG disabled to validate the pure D M^-1 D^T assembly.
    if constexpr (std::is_same_v<ElementTag, HexTag> || std::is_same_v<ElementTag, TetTag>)
    if (s.bcKind != NSStepper<KeyType, RealType, ElementTag>::BCKind::Periodic
        && std::getenv("MARS_DDT_PROBE_DIFF"))
    {
        // PSPG guard: for tet, the matrix-free applyDDTPerNode adds tau*L when
        // s.usePSPG, but the assembled A is pure D M^-1 D^T -> the probe would
        // diff. Skip (with a note) so the probe only ever reports a TRUE
        // assembly defect, not the expected PSPG term mismatch.
        if (std::is_same_v<ElementTag, TetTag> && s.usePSPG)
        {
            if (s.rank == 0)
                std::cout << "  [MARS_DDT_PROBE_DIFF] SKIPPED for tet: s.usePSPG adds "
                             "tau*L to the matrix-free operator that the assembled A omits; "
                             "rerun with PSPG off to validate pure D M^-1 D^T.\n";
        }
        else {
        // Choose probe DOFs scattered across the owned range. Skip dof 0
        // because in cavity mode it's the pressure pin and BC enforcement
        // (row-zero + col-zero) is INTENTIONALLY applied to the assembled
        // matrix but NOT to the matrix-free apply -- comparing them at the
        // pin would always show a false positive.
        std::vector<int> probeDofs;
        if (s.numOwnedDofs > 100) {
            probeDofs = { 50, 100, 500, 1500 };
        } else {
            for (int k = 1; k < std::min(s.numOwnedDofs, 5); ++k) probeDofs.push_back(k);
        }
        if (s.rank == 0)
            std::cout << "  [MARS_DDT_PROBE_DIFF] running " << probeDofs.size()
                      << " probe(s) of e_k through both apply-paths\n";

        cstone::DeviceVector<RealType> phiNode(s.nodeCount, RealType(0));
        cstone::DeviceVector<RealType> yMfNode(s.nodeCount, RealType(0));
        cstone::DeviceVector<RealType> gx(s.nodeCount, RealType(0));
        cstone::DeviceVector<RealType> gy(s.nodeCount, RealType(0));
        cstone::DeviceVector<RealType> gz(s.nodeCount, RealType(0));
        cstone::DeviceVector<RealType> xDof(s.numTotalDofs, RealType(0));
        cstone::DeviceVector<RealType> yAsmDof(s.numOwnedDofs, RealType(0));

        const int*     n2dPtr = s.d_node_to_dof.data();
        const uint8_t* ownPtr = d_nodeOwnership.data();
        size_t nNodes = s.nodeCount;
        size_t nTotal = s.numTotalDofs;
        size_t nOwned = s.numOwnedDofs;

        for (int targetDof : probeDofs)
        {
            if (targetDof >= s.numOwnedDofs) continue;
            // Reset
            cudaMemset(phiNode.data(), 0, nNodes * sizeof(RealType));
            cudaMemset(yMfNode.data(), 0, nNodes * sizeof(RealType));
            cudaMemset(xDof.data(),    0, nTotal * sizeof(RealType));
            cudaMemset(yAsmDof.data(), 0, nOwned * sizeof(RealType));

            // Set phiNode[node such that nodeToDof[node]==targetDof, owned] = 1.
            thrust::for_each(thrust::device,
                thrust::counting_iterator<size_t>(0),
                thrust::counting_iterator<size_t>(nNodes),
                [n2dPtr, ownPtr, targetDof, p = phiNode.data()]
                __device__ (size_t k) {
                    if (ownPtr[k] == 1 && n2dPtr[k] == targetDof) p[k] = RealType(1);
                });
            // Set xDof[targetDof] = 1.
            thrust::for_each(thrust::device,
                thrust::counting_iterator<int>(0), thrust::counting_iterator<int>(1),
                [targetDof, x = xDof.data()] __device__ (int) { x[targetDof] = RealType(1); });
            cudaDeviceSynchronize();

            // Forward halo of phiNode so D^T scatter sees correct ghost values.
            s.domain.exchangeNodeHalo(phiNode);

            // Matrix-free path
            applyDDTPerNode<KeyType, RealType, ElementTag>(s, phiNode, yMfNode, gx, gy, gz);

            // Manual CSR SpMV: yAsm[r] = sum_{k in rowPtr[r]..rowPtr[r+1]} A[r,k] * x[k]
            const int* rpPtr = s.d_rowPtrDDT.data();
            const int* ciPtr = s.d_colIndDDT.data();
            const RealType* vPtr = s.d_valuesDDT.data();
            const RealType* xPtr = xDof.data();
            RealType* yAsmPtr = yAsmDof.data();
            thrust::for_each(thrust::device,
                thrust::counting_iterator<int>(0), thrust::counting_iterator<int>((int)nOwned),
                [rpPtr, ciPtr, vPtr, xPtr, yAsmPtr] __device__ (int r) {
                    int rs = rpPtr[r], re = rpPtr[r + 1];
                    RealType acc = RealType(0);
                    for (int j = rs; j < re; ++j) acc += vPtr[j] * xPtr[ciPtr[j]];
                    yAsmPtr[r] = acc;
                });
            cudaDeviceSynchronize();

            // Pull both vectors back to host (small probe count, OK).
            std::vector<RealType> hMf(nNodes), hAsm(nOwned);
            std::vector<int> hN2D(nNodes);
            std::vector<uint8_t> hOwn(nNodes);
            thrust::copy(thrust::device_pointer_cast(yMfNode.data()),
                         thrust::device_pointer_cast(yMfNode.data() + nNodes), hMf.begin());
            thrust::copy(thrust::device_pointer_cast(yAsmDof.data()),
                         thrust::device_pointer_cast(yAsmDof.data() + nOwned), hAsm.begin());
            thrust::copy(thrust::device_pointer_cast(s.d_node_to_dof.data()),
                         thrust::device_pointer_cast(s.d_node_to_dof.data() + nNodes), hN2D.begin());
            thrust::copy(thrust::device_pointer_cast(d_nodeOwnership.data()),
                         thrust::device_pointer_cast(d_nodeOwnership.data() + nNodes), hOwn.begin());

            // Compare per OWNED dof. Print top-5 |diff|.
            std::vector<std::pair<int, RealType>> diffs;
            // gather yMf[node] -> per-dof
            std::vector<RealType> yMfDof(nOwned, RealType(0));
            for (size_t n = 0; n < nNodes; ++n) {
                if (hOwn[n] == 1 && hN2D[n] >= 0 && hN2D[n] < (int)nOwned)
                    yMfDof[hN2D[n]] = hMf[n];
            }
            for (int r = 0; r < (int)nOwned; ++r) {
                RealType d = hAsm[r] - yMfDof[r];
                if (std::abs(d) > 1e-12)
                    diffs.emplace_back(r, d);
            }
            std::sort(diffs.begin(), diffs.end(),
                      [](auto& a, auto& b){ return std::abs(a.second) > std::abs(b.second); });
            if (s.rank == 0) {
                RealType maxDiff = diffs.empty() ? RealType(0) : std::abs(diffs[0].second);
                std::cout << "    probe dof " << targetDof << " : "
                          << diffs.size() << " rows with |diff|>1e-12, maxDiff="
                          << std::scientific << std::setprecision(3) << maxDiff
                          << std::defaultfloat << "\n";
                for (size_t k = 0; k < std::min(diffs.size(), size_t(5)); ++k) {
                    int r = diffs[k].first;
                    std::cout << "      row " << r
                              << "  asm=" << std::scientific << std::setprecision(6) << hAsm[r]
                              << "  mf="  << yMfDof[r]
                              << "  diff="  << diffs[k].second
                              << std::defaultfloat << "\n";
                }
            }
        }
        } // end else (PSPG-off probe body)
    }

#ifdef MARS_ENABLE_HYPRE
    // --implicit-advection routes the velocity solve to Hypre GMRES regardless
    // of --solver, so it needs the global numbering even when the pressure
    // solve stays on the in-house CG.
    if (s.solverKind == SolverKind::Hypre || s.implicitAdvection)
    {
        // Build contiguous global-DOF numbering (same recipe as
        // mars_amr_advdiff/mars_amr_pressure_poisson). Used by both matrix
        // solves; pre and vel share the same map since they share row layout.
        int64_t numOwnedLocal = static_cast<int64_t>(s.numOwnedDofs);
        int64_t exscan = 0;
        MPI_Exscan(&numOwnedLocal, &exscan, 1, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
        if (s.rank == 0) exscan = 0;
        s.globalRowStart    = exscan;
        s.globalRowEnd      = s.globalRowStart + numOwnedLocal;
        MPI_Allreduce(&numOwnedLocal, &s.numInteriorGlobal, 1, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);

        cstone::DeviceVector<RealType> d_nodeGlobalDof(s.nodeCount, RealType(-1));
        {
            const int* nodeToDofPtr = s.d_node_to_dof.data();
            const uint8_t* ownPtr   = d_nodeOwnership.data();
            RealType rs             = static_cast<RealType>(s.globalRowStart);
            thrust::for_each(thrust::device,
                              thrust::counting_iterator<size_t>(0),
                              thrust::counting_iterator<size_t>(s.nodeCount),
                              [nodeToDofPtr, ownPtr, rs,
                               out = d_nodeGlobalDof.data()] __device__(size_t i)
                              {
                                  if (ownPtr[i] == 1)
                                  {
                                      int dof = nodeToDofPtr[i];
                                      if (dof >= 0) out[i] = rs + static_cast<RealType>(dof);
                                  }
                              });
            s.domain.exchangeNodeHalo(d_nodeGlobalDof);
        }
        // Build the local-DOF -> global-DOF map directly on the device. The
        // per-node d_nodeGlobalDof has already been halo-exchanged above, so
        // ghost slots have the owner's global ID.
        s.d_localToGlobalDof.resize(s.numTotalDofs);
        thrust::fill(s.d_localToGlobalDof.begin(),
                     s.d_localToGlobalDof.end(),
                     HYPRE_BigInt(-1));
        {
            const int* nodeToDofPtr  = s.d_node_to_dof.data();
            const RealType* gPtr     = d_nodeGlobalDof.data();
            HYPRE_BigInt* outPtr     = thrust::raw_pointer_cast(s.d_localToGlobalDof.data());
            thrust::for_each(thrust::device,
                              thrust::counting_iterator<size_t>(0),
                              thrust::counting_iterator<size_t>(s.nodeCount),
                              [nodeToDofPtr, gPtr, outPtr] __device__(size_t i)
                              {
                                  int dof = nodeToDofPtr[i];
                                  if (dof >= 0)
                                  {
                                      RealType g = gPtr[i];
                                      if (g >= RealType(0))
                                          outPtr[dof] = static_cast<HYPRE_BigInt>(g);
                                  }
                              });
        }
        cudaDeviceSynchronize();
        pt.lap("Hypre global DOF map (on-device)");
    }
#endif

    // Allocate the per-step solution / staging buffers (all per-node, sized
    // nodeCount so ghost slots are addressable).
    auto zfill = [&](cstone::DeviceVector<RealType>& v) {
        v.resize(s.nodeCount);
        thrust::fill(thrust::device_pointer_cast(v.data()),
                     thrust::device_pointer_cast(v.data() + s.nodeCount),
                     RealType(0));
    };
    zfill(s.d_u); zfill(s.d_v); zfill(s.d_w);
    zfill(s.d_uStar); zfill(s.d_vStar); zfill(s.d_wStar);
    zfill(s.d_uStarStar); zfill(s.d_vStarStar); zfill(s.d_wStarStar);
    zfill(s.d_p); zfill(s.d_phi);
    zfill(s.d_gradPx); zfill(s.d_gradPy); zfill(s.d_gradPz);
    zfill(s.d_gradPhix); zfill(s.d_gradPhiy); zfill(s.d_gradPhiz);
    // BDF2/EXT2 history: velocity at n-1 and the persistent advection
    // accumulators for N(u^n) and N(u^(n-1)). bdfStep reset to 0; the very
    // first runNsStep call uses BDF1 (no history), step 1+ uses BDF2.
    if (s.useBdf2)
    {
        zfill(s.d_u_nm1); zfill(s.d_v_nm1); zfill(s.d_w_nm1);
        zfill(s.d_advU_n);   zfill(s.d_advV_n);   zfill(s.d_advW_n);
        zfill(s.d_advU_nm1); zfill(s.d_advV_nm1); zfill(s.d_advW_nm1);
        s.bdfStep = 0;
    }
    pt.lap("field allocation");

    // FIX B: seed the STANDING pressure head into p^n. p carries p=pumpDp on the
    // inlet face and p=0 on the outlet face; grad(p^n) then enters every predictor
    // and drives the through-flow from step 0. The per-step pressure solve CLAMPS
    // p^{n+1} back to the same head at both faces via the lift enforce (rhs=
    // target-p^n on d_isPressureBdryDof, which holds both faces), so the head is
    // held fixed while the interior relaxes into the inlet->outlet gradient.
    // d_p is indexed by LOCAL NODE, so set owned inlet/outlet local nodes
    // directly; the halo exchange propagates the head to ghosts. Owned-only
    // avoids a cross-rank double-write. The pump driver never calls
    // applyInitialCondition, so seed here at the end of setup.
    if (s.pumpDp > RealType(0))
    {
        std::vector<RealType> hostP(s.nodeCount, RealType(0));
        std::vector<uint8_t> hostOwnP(s.nodeCount, 0);
        thrust::copy(thrust::device_pointer_cast(d_nodeOwnership.data()),
                     thrust::device_pointer_cast(d_nodeOwnership.data() + s.nodeCount),
                     hostOwnP.begin());
        // Seed the head at the RAMP-START strength, not the full head: a full-head
        // grad(p^n) on the very first predictor is a singular velocity kick at the
        // open face that ignites the advection. pumpDpSeedScale = first-step ramp
        // (1/rampSteps when --source-ramp-steps is set, else 1). The per-step
        // ramp + lift then build the head up gently.
        const RealType seedHead = s.pumpDp * s.pumpDpSeedScale;
        for (int li : s.inletNodes)
            if (li >= 0 && (size_t)li < s.nodeCount && hostOwnP[li] == 1)
                hostP[li] = seedHead;
        for (int li : s.outletNodes)
            if (li >= 0 && (size_t)li < s.nodeCount && hostOwnP[li] == 1)
                hostP[li] = RealType(0);
        thrust::copy(hostP.begin(), hostP.end(),
                     thrust::device_pointer_cast(s.d_p.data()));
        cudaDeviceSynchronize();
        s.domain.exchangeNodeHalo(s.d_p);
        if (s.rank == 0)
            std::cout << "  FIX B: seeded head p=" << seedHead
                      << " on inlet (ramp-start = " << s.pumpDpSeedScale << "*"
                      << s.pumpDp << "), p=0 on outlet\n";
    }

    pt.report(s.rank, "setup");
}

// =============================================================================
// Set the IC -- velocity = 0 inside, lid value on top face, pressure = 0.
// Boundary node slots already carry the right values via d_uTarget etc; we
// just initialize the actual velocity arrays from those targets so the very
// first predictor sees the BC correctly. Halo exchange syncs ghost slots.
// =============================================================================

template<typename RealType>
__global__ void initialConditionKernel(const uint8_t* isBdryDof,
                                       const int* nodeToDof,
                                       const uint8_t* ownership,
                                       const RealType* uTarget,
                                       const RealType* vTarget,
                                       const RealType* wTarget,
                                       RealType* u,
                                       RealType* v,
                                       RealType* w,
                                       size_t numNodes,
                                       // If nonzero, set interior u=interiorU
                                       // instead of u=0 (pump free-stream IC).
                                       RealType interiorU,
                                       RealType interiorV,
                                       RealType interiorW)
{
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= numNodes) return;
    // Default interior = (interiorU, interiorV, interiorW). For cavity that is
    // (0,0,0); for pump flow it is the free-stream (Uinf, 0, 0) so step 1's
    // predictor doesn't see a 1-cell-thick velocity discontinuity at the inlet
    // and extra Dirichlet faces.
    RealType uu = interiorU, vv = interiorV, ww = interiorW;
    if (ownership[i] == 1)
    {
        int dof = nodeToDof[i];
        if (dof >= 0 && isBdryDof[dof])
        {
            uu = uTarget[i]; vv = vTarget[i]; ww = wTarget[i];
        }
    }
    u[i] = uu; v[i] = vv; w[i] = ww;
}

// Smooth low-mode perturbation on interior (v, w) so the wing system has
// a broken symmetry for body force / advection to amplify. Coordinate-based
// (sinusoidal) rather than per-DOF white noise: white-noise IC fails the
// implicit-diffusion CG on high-aspect-ratio boundary-layer cells because
// the noise wavelength is below the mesh's local resolution in the wall-
// normal direction, producing huge K*u_perturb and an ill-conditioned RHS.
// NekRS's userdat2 examples (eddy_uv, taylor_green) use exactly this form:
// few-mode trigonometric perturbation, eps*Uinf*sin(k*x)... amplitude.
// Owned nodes only; halo resyncs ghosts after.
template<typename RealType>
__global__ void perturbInteriorVWKernel(const uint8_t* isBdryDof,
                                        const int* nodeToDof,
                                        const uint8_t* ownership,
                                        const RealType* nodeX,
                                        const RealType* nodeY,
                                        const RealType* nodeZ,
                                        RealType* v,
                                        RealType* w,
                                        size_t numNodes,
                                        RealType amplitude,
                                        RealType kx, RealType ky, RealType kz,
                                        int numOwnedDofs)
{
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= numNodes) return;
    if (ownership[i] != 1) return;
    int dof = nodeToDof[i];
    if (dof < 0 || dof >= numOwnedDofs) return;
    if (isBdryDof[dof]) return;
    RealType x = nodeX[i], y = nodeY[i], z = nodeZ[i];
    // v: sin(kx*x) * cos(ky*y) * sin(kz*z) -- divergence-friendly, low-mode
    // w: cos(kx*x) * sin(ky*y) * cos(kz*z) -- distinct phase so v,w differ
    RealType vp = sin(kx * x) * cos(ky * y) * sin(kz * z);
    RealType wp = cos(kx * x) * sin(ky * y) * cos(kz * z);
    v[i] += amplitude * vp;
    w[i] += amplitude * wp;
}

template<typename KeyType, typename RealType, typename ElementTag = HexTag>
void applyInitialCondition(NSStepper<KeyType, RealType, ElementTag>& s)
{
    const auto& d_nodeOwnership = s.ownershipMap();
    int nBlocks = (s.nodeCount + s.blockSize - 1) / s.blockSize;
    // Interior IC: cavity/channel start from rest (0,0,0). Pump default is ALSO
    // rest (pumpZeroIC) so the flow develops only from the inlet BC along the
    // real geometry; the legacy uniform (Uinf,0,0) seeds spurious +x flow in both
    // tanks (wrong for an arbitrary inlet orientation). --pump-uniform-ic restores it.
    RealType iu = 0, iv = 0, iw = 0;
    if (s.bcKind == NSStepper<KeyType, RealType, ElementTag>::BCKind::Pump && !s.pumpZeroIC)
    {
        iu = s.Uinf;
    }
    initialConditionKernel<RealType><<<nBlocks, s.blockSize>>>(
        s.d_isBdryDof.data(), s.d_node_to_dof.data(), d_nodeOwnership.data(),
        s.d_uTarget.data(), s.d_vTarget.data(), s.d_wTarget.data(),
        s.d_u.data(), s.d_v.data(), s.d_w.data(),
        s.nodeCount, iu, iv, iw);
    // Optional interior perturbation on (v, w). Required for wing/tunnel runs
    // where the IC is uniform free-stream -- a discrete steady state of the
    // predictor unless something breaks the symmetry (NekRS userdat2 pattern).
    if (s.icPerturbMag > RealType(0))
    {
        RealType amp = s.icPerturbMag * s.Uinf;
        // Few-mode trigonometric perturbation (~3 waves across each bbox axis)
        // -- well-resolved on any mesh that resolves the geometry, regardless
        // of anisotropy. Two-pi/(L/3) = 6*pi/L wavenumber.
        const RealType twoPi = RealType(2) * RealType(3.14159265358979323846);
        RealType Lx = std::max(RealType(1e-30), s.xmax - s.xmin);
        RealType Ly = std::max(RealType(1e-30), s.ymax - s.ymin);
        RealType Lz = std::max(RealType(1e-30), s.zmax - s.zmin);
        RealType kx = twoPi * RealType(3) / Lx;
        RealType ky = twoPi * RealType(3) / Ly;
        RealType kz = twoPi * RealType(3) / Lz;
        const auto& d_x = s.domain.getNodeX();
        const auto& d_y = s.domain.getNodeY();
        const auto& d_z = s.domain.getNodeZ();
        perturbInteriorVWKernel<RealType><<<nBlocks, s.blockSize>>>(
            s.d_isBdryDof.data(), s.d_node_to_dof.data(), d_nodeOwnership.data(),
            d_x.data(), d_y.data(), d_z.data(),
            s.d_v.data(), s.d_w.data(), s.nodeCount, amp, kx, ky, kz,
            s.numOwnedDofs);
        if (s.rank == 0)
        {
            // Force scientific 4-sig-figs to override stream state leaked
            // from prior std::fixed/std::setprecision(2) used by pt.lap printer.
            auto oldFlags = std::cout.flags();
            std::cout << std::scientific << std::setprecision(4)
                      << "IC perturbation: (v, w) += eps*Uinf * smooth-mode-3, eps=" << s.icPerturbMag
                      << " Uinf=" << s.Uinf << " amplitude=" << amp
                      << " kx,ky,kz=(" << kx << "," << ky << "," << kz << ")"
                      << "  (NekRS userdat2 trig-mode pattern)\n";
            std::cout.flags(oldFlags);
        }
    }
    thrust::fill(thrust::device_pointer_cast(s.d_p.data()),
                 thrust::device_pointer_cast(s.d_p.data() + s.nodeCount),
                 RealType(0));
    cudaDeviceSynchronize();
    s.domain.exchangeNodeHalo(s.d_u);
    s.domain.exchangeNodeHalo(s.d_v);
    s.domain.exchangeNodeHalo(s.d_w);
    s.domain.exchangeNodeHalo(s.d_p);
}

// =============================================================================
// One projection-method step. d_u/v/w and d_p come in as the n-state and leave
// as the (n+1)-state. All halo exchanges between substeps are explicit.
// =============================================================================

// Helper: per-component velocity solve. b is built by the caller into b_rhs;
// the solve writes the per-DOF solution into x, which we then scatter back to
// the per-node array qOut. Returns iteration count.
template<typename KeyType, typename RealType, typename ElementTag = HexTag>
int solveOneComponent(NSStepper<KeyType, RealType, ElementTag>& s,
                      cstone::DeviceVector<RealType>& b_rhs,
                      cstone::DeviceVector<RealType>& xVec,
                      cstone::DeviceVector<RealType>& qOut,
                      typename NSStepper<KeyType, RealType, ElementTag>::Matrix& A,
                      KrylovHint krylov = KrylovHint::PCG,
                      bool forceCG = false,
                      const RealType* unscaleInvSqrt = nullptr,
                      typename NSStepper<KeyType, RealType, ElementTag>::Matrix* precondMat = nullptr,
                      // Take the Hypre GMRES branch whatever --solver says. The only
                      // caller is the --implicit-advection velocity solve, whose matrix
                      // (3M/2dt + nu*K + C) is NON-SYMMETRIC -- CG is not valid on it,
                      // and the in-house GMRES cannot take the rectangular owned-row /
                      // ghost-column CSR these matrices use.
                      bool forceGmres = false)
{
    bool converged = false;
    int iters = 0;

    // forceCG keeps a solve on the in-house matrix-free CG even when
    // solverKind==Hypre. Used for the VELOCITY matrix (M/dt + nu*K), which is
    // mass-dominated / near-diagonal -- BoomerAMG is the wrong tool there (it
    // exits in ~1 iter returning x~0 -> u**=0 -> dead run). Hypre is reserved
    // for the ill-conditioned DDT PRESSURE operator, which is what needs AMG.
    if ((s.solverKind == SolverKind::CG || forceCG) && !forceGmres)
    {
        ConjugateGradientSolver<RealType, int, cstone::execution::Gpu> solver(s.maxIter, s.tolerance);
        solver.setVerbose(false);
        solver.setOwnedSize(s.numOwnedDofs);
        if (s.numRanks > 1)
        {
            const int* dofMapPtr = s.d_node_to_dof.data();
            auto& dom = s.domain;
            // Periodic-aware halo exchange. The standard cstone exchange syncs
            // owners->ghosts for ordinary shared nodes. For multi-rank periodic
            // we additionally broadcast master->slave on the search vector p
            // every iteration, otherwise the periodic-image DOF columns that
            // the assembler put in the matrix reference stale values, A*p
            // produces garbage, and pAp<=0 -> CG breakdown -> NaN.
            const int* partnerPtr = (s.bcKind == NSStepper<KeyType, RealType, ElementTag>::BCKind::Periodic
                                     && s.periodicMap)
                                    ? s.periodicMap->d_periodicPartner.data()
                                    : nullptr;
            size_t nNodes = s.nodeCount;
            int bs = s.blockSize;
            // Path B: pass the cross-rank-slave skip mask so the per-iter
            // broadcast does NOT overwrite p[slave_owned_dof]. Slave rows are
            // Dirichlet-identity (1 * x[slave] = 0), so we want p[slave] to
            // stay 0 throughout the iteration -- otherwise the broadcast
            // re-introduces the spurious coupling.
            const uint8_t* xrSkipPtr = (s.bcKind == NSStepper<KeyType, RealType, ElementTag>::BCKind::Periodic
                                        && !s.d_isPeriodicXRSlaveDof.empty())
                                       ? s.d_isPeriodicXRSlaveDof.data() : nullptr;
            int nOwnedDofs = s.numOwnedDofs;
            // Probe 3: capture firstSlaveDof and a flag for the first 2 callback
            // invocations so we can verify p[firstSlaveDof] stays 0.
            const bool pathbDbg = (std::getenv("MARS_PERIODIC_PATHB_DBG") != nullptr);
            int firstSlaveDof = -1;
            if (pathbDbg && xrSkipPtr != nullptr)
            {
                // Find the first dof with mask==1 on host.
                std::vector<uint8_t> hMask(nOwnedDofs);
                cudaMemcpy(hMask.data(), xrSkipPtr,
                           nOwnedDofs * sizeof(uint8_t),
                           cudaMemcpyDeviceToHost);
                for (int i = 0; i < nOwnedDofs; ++i)
                    if (hMask[i]) { firstSlaveDof = i; break; }
            }
            std::shared_ptr<int> callCounter = std::make_shared<int>(0);
            int rankCapture = s.rank;
            solver.setHaloExchangeCallback(
                [&dom, dofMapPtr, partnerPtr, nNodes, bs, xrSkipPtr, nOwnedDofs,
                 pathbDbg, firstSlaveDof, callCounter, rankCapture]
                (cstone::DeviceVector<RealType>& p)
                {
                    // Probe 3a: read p[firstSlaveDof] BEFORE halo exchange/broadcast
                    RealType pBefore = RealType(0), pAfter = RealType(0);
                    if (pathbDbg && firstSlaveDof >= 0 && *callCounter < 3)
                    {
                        cudaMemcpy(&pBefore,
                                   p.data() + firstSlaveDof,
                                   sizeof(RealType), cudaMemcpyDeviceToHost);
                    }
                    dom.exchangeNodeHalo(p, dofMapPtr);
                    if (partnerPtr)
                    {
                        int grd = int((nNodes + bs - 1) / bs);
                        mars::fem::periodicBroadcastDofKernel<RealType>
                            <<<grd, bs>>>(partnerPtr, dofMapPtr, nNodes, p.data(),
                                          xrSkipPtr, nOwnedDofs);
                        cudaDeviceSynchronize();
                    }
                    // Probe 3b: read p[firstSlaveDof] AFTER halo+broadcast.
                    // If the skip-mask works, pAfter MUST equal pBefore (the
                    // broadcast skipped this slot). If pAfter != pBefore, the
                    // skip-mask is being ignored.
                    if (pathbDbg && firstSlaveDof >= 0 && *callCounter < 3)
                    {
                        cudaMemcpy(&pAfter,
                                   p.data() + firstSlaveDof,
                                   sizeof(RealType), cudaMemcpyDeviceToHost);
                        std::cerr << "[pathb-dbg rank " << rankCapture
                                  << " cgcall=" << *callCounter
                                  << "] firstSlaveDof=" << firstSlaveDof
                                  << " p_before=" << pBefore
                                  << " p_after=" << pAfter
                                  << " (expect equal)" << std::endl;
                    }
                    ++(*callCounter);
                });

            // Path B end-state: slave rows are now Dirichlet-identity rows
            // (A[slave,:]=0, A[slave,slave]=1, b[slave]=0). Master rows carry
            // the full physics via the master-ghost columns the assembler
            // already populated on the master-owner rank. The post-solve
            // crossRankPeriodicBroadcastDof on xVec restores x[slave]=x[master].
            // spmvPostCallback is not needed -- Ap[slave]=p[slave]=0, so the
            // slave's contribution to dot(p,Ap) is bit-exact zero.
        }

        converged = solver.solve(A, b_rhs, xVec);
        iters = solver.getIterations();
    }
    else
    {
#ifdef MARS_ENABLE_HYPRE
        // Env MARS_HYPRE_PRECOND=jacobi switches BoomerAMG -> Jacobi for debug.
        // Env MARS_HYPRE_KRYLOV=pcg|gmres (DEBUG ONLY) overrides the caller's
        // hint. Production behavior: PCG default; DDT pressure call passes
        // GMRES explicitly.
        // forceGmres wins over the env knob: PCG on a non-symmetric matrix is
        // wrong, not just slow, so it must not be reachable by mistake.
        // Retained boundary columns make a nonzero Dirichlet row system nonsymmetric.
        // So do the face-flux projection's outlet rows (Robin rows: row-only).
        const bool outletPressure = (s.outletBeta >= RealType(0) || s.outletPressureLift || s.useFaceFlux) && &A == &s.Apre;
        KrylovHint krylovEff = (forceGmres || outletPressure) ? KrylovHint::GMRES : krylov;
        // Both outlet variants require GMRES regardless of the debug override.
        if (!forceGmres && !outletPressure)
        {
            const char* kEnv = std::getenv("MARS_HYPRE_KRYLOV");
            if (kEnv)
            {
                std::string v(kEnv);
                if      (v == "pcg")   krylovEff = KrylovHint::PCG;
                else if (v == "gmres") krylovEff = KrylovHint::GMRES;
            }
        }
        if (krylovEff == KrylovHint::PCG)
        {
            using HSol = mars::fem::HyprePCGSolver<RealType, int, cstone::execution::Gpu>;
            auto precond = HSol::BOOMERAMG;
            {
                const char* p = std::getenv("MARS_HYPRE_PRECOND");
                if (p && std::string(p) == "jacobi") precond = HSol::JACOBI;
            }
            HSol hypreSolver(MPI_COMM_WORLD, s.maxIter, s.tolerance, precond);
            hypreSolver.setVerbose(false);
            converged = hypreSolver.solve(
                A, b_rhs, xVec,
                static_cast<int>(s.globalRowStart), static_cast<int>(s.globalRowEnd),
                0, static_cast<int>(s.numInteriorGlobal),
                s.d_localToGlobalDof);
            iters = converged ? hypreSolver.getLastIterations() : -2;
            if (s.rank == 0 && hypreSolver.getLastFinalResidual() > s.tolerance * 10)
            {
                std::cout << "  [hypre-pcg] iters=" << hypreSolver.getLastIterations()
                          << " final_res=" << hypreSolver.getLastFinalResidual()
                          << " (tol=" << s.tolerance << ", looser than expected)\n";
            }
        }
        else  // KrylovHint::GMRES
        {
            using HSol = mars::fem::HypreGMRESSolver<RealType, int, cstone::execution::Gpu>;
            // forceGmres == the --implicit-advection VELOCITY solve. NOTE: the
            // "mass-dominated, so Jacobi is near-exact" claim this used to make is
            // WRONG once C(u^n) is in the matrix -- |C|/|M| ~ (2/3)*CFL, so above
            // CFL ~ 1.5 convection dominates and Jacobi stagnates. --supg restores
            // the diagonal that makes Jacobi viable again. BoomerAMG still returns
            // x~0 here (see the forceCG note above). Pin Jacobi locally instead of via
            // MARS_HYPRE_PRECOND: that env var is read by every Hypre solve, so using
            // it here would also strip AMG off the PRESSURE solve, which needs it
            // (measured: cg_p 24 -> 2000 at the iteration cap).
            auto precond = forceGmres ? HSol::JACOBI : HSol::BOOMERAMG;
            {
                const char* p = std::getenv("MARS_HYPRE_PRECOND");
                if (p && std::string(p) == "jacobi") precond = HSol::JACOBI;
            }
            HSol hypreSolver(MPI_COMM_WORLD, s.maxIter, s.tolerance, precond);
            hypreSolver.setVerbose(false);
            // Hypre also needs coarse-level l1 norms when no coarsening occurs.
            if (s.outletPressureLift && outletPressure && precond == HSol::BOOMERAMG)
                hypreSolver.setAMGCoarseRelaxType(18);
            // Schur-complement preconditioning: when solving the Gram operator
            // A_fem (AMG-hostile), build the AMG V-cycle on the spectrally-
            // equivalent Galerkin K (precondMat) instead. K shares A_fem's
            // partition. nullptr -> classic AMG-on-A.
            if (precondMat != nullptr) hypreSolver.setPrecondMatrix(precondMat);
            if (outletPressure && s.outlet_profile.enabled())
                hypreSolver.set_profile(&s.outlet_profile);
            converged = hypreSolver.solve(
                A, b_rhs, xVec,
                static_cast<int>(s.globalRowStart), static_cast<int>(s.globalRowEnd),
                0, static_cast<int>(s.numInteriorGlobal),
                s.d_localToGlobalDof);
            // ACCEPT a best-effort pressure solve. A projection step does NOT need
            // a machine-precision phi every step -- a partial solve still removes
            // most of the divergence (the leftover is corrected next step). The
            // strict (final_res<tol) gate threw away a nonzero, useful xVec when
            // the solve stalled short of 1e-8 (Jacobi got to ~7e-3 -> rejected ->
            // phi=0 -> dead). Accept when the relative residual is below a usable
            // threshold (MARS_HYPRE_ACCEPT_RES) AND xVec is finite. Default 1e-6:
            // a properly-converged AMG solve reaches this easily; the old loose
            // 1e-2 admitted under-resolved huge-amplitude phi (res~2e-4) that blew
            // up the corrector. If a solve can't reach 1e-6 we WANT it rejected
            // (phi stays at the warm-started prior) rather than scattering garbage.
            RealType acceptRes = RealType(1e-6);
            if (const char* ev = std::getenv("MARS_HYPRE_ACCEPT_RES"))
            { double v = std::atof(ev); if (v > 0) acceptRes = RealType(v); }
            // Best-effort acceptance must NOT swallow the null-mode false
            // convergence: a tiny relative residual on an x~0 solution still
            // passes the residual test, but that x is the null vector, not a
            // projection. Require both a usable residual AND a non-null x.
            bool nullSol = hypreSolver.lastReturnedNullSolution();
            bool usable  = (hypreSolver.getLastFinalResidual() < acceptRes) && !nullSol;
            converged = converged || usable;
            iters = converged ? hypreSolver.getLastIterations() : -2;
            if (s.rank == 0 && (hypreSolver.getLastFinalResidual() > s.tolerance * 10 || nullSol))
            {
                std::cout << "  [hypre-gmres] iters=" << hypreSolver.getLastIterations()
                          << " final_res=" << hypreSolver.getLastFinalResidual()
                          << " |x|max=" << hypreSolver.getLastSolutionMax()
                          << " nullSol=" << (nullSol ? 1 : 0)
                          << " accepted=" << (converged ? 1 : 0)
                          << " (tol=" << s.tolerance << ")\n";
            }
        }
#else
        if (s.rank == 0)
            std::cerr << "ERROR: " << (forceGmres ? "--implicit-advection" : "--solver=hypre")
                      << " needs Hypre but MARS was built without MARS_ENABLE_HYPRE\n";
        MPI_Abort(MPI_COMM_WORLD, 1);
#endif
    }
    cudaDeviceSynchronize();

    // FEM-Gram symmetric-Jacobi un-scaling: the solved system was A_hat y = b_hat
    // with A_hat = D^-1/2 A_fem D^-1/2, so xVec currently holds y. Recover the
    // TRUE solution x = D^-1/2 y BEFORE the trace/scatter so s.d_phi gets the
    // physical phi and any downstream guard sees the true magnitude. Owned DOFs
    // only (the per-DOF invSqrt is owned-indexed; ghost slots of xVec are stale
    // and overwritten by the scatter+halo anyway). nullptr (every other caller)
    // -> no-op, byte-identical.
    if (unscaleInvSqrt != nullptr && s.numOwnedDofs > 0)
    {
        int ub = (s.numOwnedDofs + s.blockSize - 1) / s.blockSize;
        applyInvSqrtScaleKernel<RealType><<<ub, s.blockSize>>>(
            unscaleInvSqrt, xVec.data(), s.numOwnedDofs);
        cudaDeviceSynchronize();
    }

    // One-shot diagnostic: did the solve converge, and is xVec nonzero?
    // Pins down whether phi=0 is (a) converged=false -> no scatter, or
    // (b) scatter happens but xVec~0. Env-gated, rank 0.
    if (std::getenv("MARS_SOLVE_TRACE") && s.rank == 0 && s.numOwnedDofs > 0)
    {
        auto xp = thrust::device_pointer_cast(xVec.data());
        RealType xMax = mars::transformReduce(xp, xp + s.numOwnedDofs,
            [] __device__ (RealType v) -> RealType { return fabs(v); },
            RealType(0), thrust::maximum<RealType>());
        std::cout << "  [solve-trace] converged=" << (converged ? 1 : 0)
                  << " iters=" << iters << " |xVec|max=" << std::scientific << xMax
                  << std::defaultfloat << "\n";
    }

    // Only scatter a CONVERGED solution into qOut. A failed Hypre solve
    // (error 1 on the near-singular DDT operator) can leave xVec holding
    // partial garbage; scattering it would poison qOut (= phi) and the
    // corrector would turn that into a NaN velocity field, cascading the
    // whole run. On failure we leave qOut untouched (caller warm-started it
    // to its previous value) and signal -2 so the step is recognizably bad.
    if (converged)
    {
        // Path B: before scattering xVec back to per-node qOut, fix up
        // cross-rank slave DOFs by an MPI broadcast from the master's owner
        // rank. Slave rows were Dirichlet-identity with b[slave]=0, so the
        // solve produced x[slave]=0; the broadcast overwrites that with the
        // master's converged value so the scatter writes the correct per-node
        // value. No-op on single-rank / non-periodic / empty cross-rank-pair.
        // Post-solve broadcast disabled: the new cross-rank DOF collapse points
        // slave nodeToDof at the master's ghost DOF, so scatterDofToNodeKernel
        // below writes x[master_ghost_dof] (synced by cstone halo from
        // master_owned on the master rank) into the slave's per-node slot
        // automatically. No MPI patch needed.
        if (false && s.numRanks > 1
            && s.bcKind == NSStepper<KeyType, RealType, ElementTag>::BCKind::Periodic
            && s.periodicMap != nullptr
            && !s.periodicMap->cross_.peers_.empty())
        {
            mars::fem::crossRankPeriodicBroadcastDof<KeyType, RealType>(
                *s.periodicMap, s.d_node_to_dof.data(), xVec);

            // MARS_PERIODIC_PATHB_CHECK=1: assert x[slave_owned_dof_A] equals
            // x[master_owned_dof_D] for up to N probed cross-rank pairs. Both
            // sides should see the same value after the broadcast.
            if (std::getenv("MARS_PERIODIC_PATHB_CHECK") != nullptr)
            {
                const auto& xr = s.periodicMap->cross_;
                const int sendTotal = xr.sendOffsets_.empty() ? 0 : xr.sendOffsets_.back();
                const int recvTotal = xr.recvOffsets_.empty() ? 0 : xr.recvOffsets_.back();
                const int N_PROBE = 4;

                std::vector<int> h_sendIds(sendTotal);
                std::vector<int> h_recvIds(recvTotal);
                std::vector<int> h_n2d(s.nodeCount);
                std::vector<RealType> h_xVec(s.numOwnedDofs);
                if (sendTotal > 0)
                    cudaMemcpy(h_sendIds.data(), xr.d_sendOwnedSlaveIds_.data(),
                               sendTotal*sizeof(int), cudaMemcpyDeviceToHost);
                if (recvTotal > 0)
                    cudaMemcpy(h_recvIds.data(), xr.d_recvOwnedMasterIds_.data(),
                               recvTotal*sizeof(int), cudaMemcpyDeviceToHost);
                cudaMemcpy(h_n2d.data(), s.d_node_to_dof.data(),
                           s.nodeCount*sizeof(int), cudaMemcpyDeviceToHost);
                cudaMemcpy(h_xVec.data(), xVec.data(),
                           s.numOwnedDofs*sizeof(RealType), cudaMemcpyDeviceToHost);

                auto mpiType = std::is_same_v<RealType, double> ? MPI_DOUBLE : MPI_FLOAT;
                for (size_t pi = 0; pi < xr.peers_.size(); ++pi)
                {
                    int peer = xr.peers_[pi];
                    int sCnt = xr.sendOffsets_[pi+1] - xr.sendOffsets_[pi];
                    int rCnt = xr.recvOffsets_[pi+1] - xr.recvOffsets_[pi];
                    int nProbe = std::min(N_PROBE, std::max(sCnt, rCnt));
                    std::vector<RealType> mineMaster(nProbe, RealType(0));
                    for (int k = 0; k < std::min(nProbe, rCnt); ++k)
                    {
                        int node = h_recvIds[xr.recvOffsets_[pi] + k];
                        int dof = h_n2d[node];
                        if (dof >= 0 && dof < s.numOwnedDofs) mineMaster[k] = h_xVec[dof];
                    }
                    std::vector<RealType> peerMaster(nProbe, RealType(0));
                    MPI_Sendrecv(mineMaster.data(), nProbe, mpiType, peer, 0xB0B0,
                                 peerMaster.data(), nProbe, mpiType, peer, 0xB0B0,
                                 xr.comm_, MPI_STATUS_IGNORE);
                    if (sCnt > 0)
                    {
                        int fails = 0;
                        for (int k = 0; k < std::min(nProbe, sCnt); ++k)
                        {
                            int snode = h_sendIds[xr.sendOffsets_[pi] + k];
                            int sdof  = h_n2d[snode];
                            RealType mine = (sdof >= 0 && sdof < s.numOwnedDofs)
                                            ? h_xVec[sdof] : RealType(0);
                            if (mine != peerMaster[k]) ++fails;
                        }
                        std::cerr << "[pathb-check rank " << s.rank
                                  << " <-> peer " << peer
                                  << "] " << (fails == 0 ? "PASS" : "FAIL")
                                  << " (" << fails << "/" << std::min(nProbe, sCnt)
                                  << " slave!=master)" << std::endl;
                    }
                }
                MPI_Barrier(xr.comm_);
            }
        }

        int nBlocks = (s.nodeCount + s.blockSize - 1) / s.blockSize;
        scatterDofToNodeKernel<RealType><<<nBlocks, s.blockSize>>>(
            xVec.data(), s.d_node_to_dof.data(), qOut.data(), s.nodeCount);
        cudaDeviceSynchronize();
    }

    return converged ? iters : -2;
}

// =============================================================================
// Phase E: matrix-free pressure-Poisson SpMV  A phi = (D M^{-1} D^T) phi.
//
// D is the per-node divergence scatter, D^T its literal transpose. A is SPSD:
//   phi^T A phi = (D^T phi)^T M^{-1} (D^T phi) >= 0.
// The transpose scatter (0.5*(p[L]-p[R])*A_f same-sign to L and R) integrates
// to D^T p ~ -V grad(p), so M^{-1} D^T ~ -grad. The corrector
//   u^{n+1} = u** - (dt/rho) * (M^{-1} D^T phi)
// therefore adds + (dt/rho) grad(phi) to u**, and closing  D u^{n+1} = 0  gives
//   A phi = -(rho/dt) D u**   (RHS sign matches the K-path's buildPressureRhs).
// The K-path lacks this algebraic identity: K (Galerkin Laplacian from
// assembleFull) is NOT D M^{-1} D^T, so its phi only approximately cancels
// D u**. The DDT path cancels exactly, hence div_max ~ roundoff every step.
// =============================================================================

// out = A phi = (D M^{-1} D^T) phi. gxAcc/gyAcc/gzAcc are caller-allocated
// scratch reused across CG iterations (no allocation in the hot path).
// Mirrors mars_amr_ddt.cu's applyDDT (Stages 1+2 validated). Local addition:
// identity-row enforcement (out[i]=phi[i]) on Dirichlet pressure DOFs --
// either a single corner pin (cavity) or the d_isPressureBdryDof mask over
// the outflow face (channel). Combined with b[i]=0 at the same slots, phi is
// pinned to 0 there exactly.
// Default arg for ElementTag is specified ONLY on the forward decl above
// (~line 1661); repeating it here is a C++ "redefinition of default
// argument" error.
template<typename KeyType, typename RealType, typename ElementTag>
void applyDDTPerNode(NSStepper<KeyType, RealType, ElementTag>& s,
                     cstone::DeviceVector<RealType>& phi,
                     cstone::DeviceVector<RealType>& outAcc,
                     cstone::DeviceVector<RealType>& gxAcc,
                     cstone::DeviceVector<RealType>& gyAcc,
                     cstone::DeviceVector<RealType>& gzAcc)
{
    // Matrix-free D M^-1 D^T operator. Element-generic: steps a/b/c go through
    // the templated applyDivTransposePerNodeKernel / computeDivergencePerNodeKernel
    // (which read c0..c3 only for tet), and the halo/periodic/normalize helpers
    // are element-agnostic. connPtrs<ElementTag> sets c4..c7 = nullptr for tet.
    // The only hex-specific code is the Bochev-Dohrmann lambda below (n[8],
    // n[6], c4..c7 deref), which is already dead (if(false)) AND now also
    // if constexpr(hex)-gated so it never compiles for tet.
    const auto& d_nodeOwnership = s.ownershipMap();
    const auto& d_conn          = s.domain.getElementToNodeConnectivity();
    // connPtrs gives NodesPerElem pointers; c4..c7 stay nullptr for tet (the
    // templated Phase-1 kernels read c0..c3 only when ElementTag==TetTag).
    auto cp = connPtrs<ElementTag, KeyType>(d_conn);
    const KeyType* c0 = cp[0]; const KeyType* c1 = cp[1];
    const KeyType* c2 = cp[2]; const KeyType* c3 = cp[3];
    const KeyType* c4 = nullptr; const KeyType* c5 = nullptr;
    const KeyType* c6 = nullptr; const KeyType* c7 = nullptr;
    if constexpr (std::is_same_v<ElementTag, HexTag>) { c4 = cp[4]; c5 = cp[5]; c6 = cp[6]; c7 = cp[7]; }
    // OWNED-only per-element scatter. Each rank owns its share of the elements
    // it sees; rank-boundary face contributions are picked up by the OWNER side
    // of the face and then routed to the ghost side via reverseExchangeNodeHaloAdd
    // immediately below. Looping owned+halo here would DOUBLE-COUNT shared faces
    // because the halo element on this rank is the same physical element the
    // owning rank already scatters, and reverseExchangeNodeHaloAdd then folds the
    // ghost-side contribution back. Restored to the proven-green pattern from
    // commit 5da5d6a (regression: div_max=1.65e-5 at cube16 cavity step 500).
    const size_t startElem = s.domain.startIndex();
    const size_t numLocal  = s.domain.localElementCount();
    const int eBlocks    = numLocal > 0 ? int((numLocal + s.blockSize - 1) / s.blockSize) : 0;
    const int nodeBlocks = (s.nodeCount + s.blockSize - 1) / s.blockSize;

    auto zeroVec = [&](cstone::DeviceVector<RealType>& v) {
        thrust::fill(thrust::device_pointer_cast(v.data()),
                     thrust::device_pointer_cast(v.data() + s.nodeCount), RealType(0));
    };

    // Step a: g = D^T phi (un-normalized per-node 3-vector accumulator).
    zeroVec(gxAcc); zeroVec(gyAcc); zeroVec(gzAcc);
    if (eBlocks > 0)
    {
        applyDivTransposePerNodeKernel<KeyType, RealType, ElementTag><<<eBlocks, s.blockSize>>>(
            c0, c1, c2, c3, c4, c5, c6, c7, phi.data(),
            s.d_areaVec_x.data(), s.d_areaVec_y.data(), s.d_areaVec_z.data(),
            gxAcc.data(), gyAcc.data(), gzAcc.data(), startElem, numLocal);
        cudaDeviceSynchronize();
    }
    // Reverse-halo each component so the owner sees contributions from neighbor
    // ranks' local elements at corner-only-neighbor nodes.
    s.domain.reverseExchangeNodeHaloAdd(gxAcc);
    s.domain.reverseExchangeNodeHaloAdd(gyAcc);
    s.domain.reverseExchangeNodeHaloAdd(gzAcc);
    maybePeriodicSum<KeyType, RealType, ElementTag>(s, gxAcc);
    maybePeriodicSum<KeyType, RealType, ElementTag>(s, gyAcc);
    maybePeriodicSum<KeyType, RealType, ElementTag>(s, gzAcc);

    // Step b: g <- M^{-1} g (in-place; gather is same-index, safe).
    normalizeGradientPerNodeKernel<RealType><<<nodeBlocks, s.blockSize>>>(
        gxAcc.data(), gyAcc.data(), gzAcc.data(), s.d_massNode.data(),
        s.d_node_to_dof.data(), d_nodeOwnership.data(),
        gxAcc.data(), gyAcc.data(), gzAcc.data(), s.nodeCount);
    cudaDeviceSynchronize();
    // Forward halo: D-scatter in step c reads g[iL], g[iR] at ghost slots too.
    s.domain.exchangeNodeHalo(gxAcc);
    s.domain.exchangeNodeHalo(gyAcc);
    s.domain.exchangeNodeHalo(gzAcc);

    // Step c: out = D g (un-normalized per-node divergence accumulator).
    zeroVec(outAcc);
    if (eBlocks > 0)
    {
        computeDivergencePerNodeKernel<KeyType, RealType, ElementTag><<<eBlocks, s.blockSize>>>(
            c0, c1, c2, c3, c4, c5, c6, c7,
            gxAcc.data(), gyAcc.data(), gzAcc.data(),
            s.d_areaVec_x.data(), s.d_areaVec_y.data(), s.d_areaVec_z.data(),
            outAcc.data(), startElem, numLocal);
        cudaDeviceSynchronize();
    }
    s.domain.reverseExchangeNodeHaloAdd(outAcc);
    // Diagnostic gate: MARS_DDT_NO_PERIODIC_SUM=1 disables the cross-rank
    // slave->master Ap sum on the SpMV result. Under the conditional-collapse
    // design, slave_on_A and master_on_D are separate owned DOFs representing
    // two distinct equations. The cross-rank slave->master sum was designed
    // for the OLD shared-DOF design and now merges two equations -> non-SPD.
    // Standard cstone reverseExchangeNodeHaloAdd already routes per-node
    // ghost accumulations to their owners by SFC key, so the cross-rank
    // physics SHOULD be captured by the reverseExchange alone -- as long as
    // the matrix-free operator emits the correct per-node face contributions
    // and the periodic-image element is iterated on both ranks.
    if (std::getenv("MARS_DDT_NO_PERIODIC_SUM") == nullptr)
    {
        maybePeriodicSum<KeyType, RealType, ElementTag>(s, outAcc);
    }
    else if (std::getenv("MARS_DDT_PROBE") != nullptr && s.rank == 0)
    {
        // One-shot print so we see the gate is active.
        static bool printed = false;
        if (!printed) { std::cerr << "[ddt] periodic-sum DISABLED on Ap" << std::endl; printed = true; }
    }

    // IMPLICIT PSPG stabilization (tet, opt-in): out += tau*L*phi so CG solves
    // (A + tau*L) phi = b. This is the CORRECT equal-order checkerboard fix and is
    // applied to the UNKNOWN phi (SPD, damps at all tau>0), NOT a div-breaking floor
    // and NOT the explicit VMS source on p^n. Placed AFTER the main operator sum +
    // halo and BEFORE the identity-row block so pinned/masked rows stay identity.
    if constexpr (std::is_same_v<ElementTag, TetTag>)
    if (s.usePSPG && eBlocks > 0)
    {
        RealType tauL = (s.pspgTau > RealType(0)) ? s.pspgTau : s.pspgTauAuto;
        if (tauL > RealType(0))
        {
            applyPSPGLaplacianTetKernel<KeyType, RealType><<<eBlocks, s.blockSize>>>(
                c0, c1, c2, c3, phi.data(),
                s.domain.getNodeX().data(), s.domain.getNodeY().data(), s.domain.getNodeZ().data(),
                s.d_areaVec_x.data(), s.d_areaVec_y.data(), s.d_areaVec_z.data(),
                tauL, outAcc.data(), startElem, numLocal);
            cudaDeviceSynchronize();
            s.domain.reverseExchangeNodeHaloAdd(outAcc);
            if (std::getenv("MARS_DDT_NO_PERIODIC_SUM") == nullptr)
                maybePeriodicSum<KeyType, RealType, ElementTag>(s, outAcc);
        }
    }

    // NOTE: BD is intentionally NOT applied to the matrix-free DDT operator.
    // Adding S*phi to (D M^-1 D^T) phi breaks the algebraic identity
    // div(u^{n+1}) = 0 that DDT is built for: the corrector
    // u^{n+1} = u** - dt/rho * grad phi cancels exactly only when phi solves
    // (D M^-1 D^T) phi = source. BD on the DDT path produces a phi that does
    // NOT cancel divergence, and the residual is proportional to the BD
    // strength -- destroying the whole point of using DDT. For periodic
    // pressure runs use --pressure-solve=K, which is regularized by BD via
    // the assembled d_valuesPre matrix.
    // if constexpr(hex): the lambda reads n[8]={c0..c7} and n[6] (fixed hex
    // 8-corner stencil). Already dead via if(false); the if constexpr keeps the
    // c4..c7 / n[6] deref out of the tet compile entirely.
    if constexpr (std::is_same_v<ElementTag, HexTag>)
    if (false && s.stabBochevDohrmann && eBlocks > 0)
    {
        RealType tau = s.stabPressureTau;
        if (tau <= 0)
        {
            RealType bx = std::max(RealType(1e-30), s.xmax - s.xmin);
            RealType by = std::max(RealType(1e-30), s.ymax - s.ymin);
            RealType bz = std::max(RealType(1e-30), s.zmax - s.zmin);
            RealType h = std::cbrt((bx * by * bz) /
                                   RealType(std::max<size_t>(1, s.elementCount)));
            // Match the K-path auto-tau (lumped BD over-stabilizes by ~27x
            // on checkerboard vs consistent form, see scratch/verify_bd.py).
            tau = h * h / RealType(8);
        }
        const RealType* d_xNode = s.domain.getNodeX().data();
        const RealType* d_yNode = s.domain.getNodeY().data();
        const RealType* d_zNode = s.domain.getNodeZ().data();
        RealType* outPtr        = outAcc.data();
        const RealType* phiPtr  = phi.data();
        thrust::for_each(thrust::device,
            thrust::counting_iterator<size_t>(0),
            thrust::counting_iterator<size_t>(numLocal),
            [c0, c1, c2, c3, c4, c5, c6, c7, startElem,
             d_xNode, d_yNode, d_zNode,
             tau, outPtr, phiPtr,
             ownPtr = d_nodeOwnership.data(), n2d = s.d_node_to_dof.data()]
            __device__ (size_t k) {
                size_t e = startElem + k;
                KeyType n[8] = {c0[e], c1[e], c2[e], c3[e], c4[e], c5[e], c6[e], c7[e]};
                RealType x0 = d_xNode[n[0]], x6 = d_xNode[n[6]];
                RealType y0 = d_yNode[n[0]], y6 = d_yNode[n[6]];
                RealType z0 = d_zNode[n[0]], z6 = d_zNode[n[6]];
                RealType V_e = fabs((x6 - x0) * (y6 - y0) * (z6 - z0));
                // S^e_ij = tau V_e (delta_ij/8 - 1/64); algebra collapses
                // (S^e phi)_i to tau V_e (phi_i - meanPhi) / 8.
                RealType phiE[8];
                #pragma unroll
                for (int i = 0; i < 8; ++i) phiE[i] = phiPtr[n[i]];
                RealType meanPhi = RealType(0);
                #pragma unroll
                for (int i = 0; i < 8; ++i) meanPhi += phiE[i];
                meanPhi *= RealType(1)/RealType(8);
                // (S phi)_i = tau V_e (phi_i - meanPhi) / 8  -- equivalent
                // to diagC phi_i + offC sum_{j!=i} phi_j after algebra.
                #pragma unroll
                for (int i = 0; i < 8; ++i) {
                    if (ownPtr[n[i]] != 1) continue;
                    if (n2d[n[i]] < 0) continue;
                    RealType contrib = tau * V_e * (phiE[i] - meanPhi) / RealType(8);
                    atomicAdd(&outPtr[n[i]], contrib);
                }
            });
        cudaDeviceSynchronize();
        s.domain.reverseExchangeNodeHaloAdd(outAcc);
        // BD scatter: same gate as the main DDT sum above.
        if (std::getenv("MARS_DDT_NO_PERIODIC_SUM") == nullptr)
        {
            maybePeriodicSum<KeyType, RealType, ElementTag>(s, outAcc);
        }
    }

    // (The sliver regularization is an identity-safe MASS floor upstream, not an
    // operator-diagonal add here -- the latter breaks div(u^{n+1})=0. See [mass-floor].)

    // Identity-row enforcement on pinned pressure DOFs (cavity: single corner;
    // channel: outflow-face mask). out[i] = phi[i] makes the row act as identity.
    const int pinDof          = s.pressurePinDof;
    const uint8_t* maskPtr    = (s.d_isPressureBdryDof.size() > 0)
                                ? s.d_isPressureBdryDof.data() : nullptr;
    if (pinDof >= 0 || maskPtr != nullptr)
    {
        const int  numOwnedDofs = s.numOwnedDofs;
        const int* dofPtr       = s.d_node_to_dof.data();
        const uint8_t* ownPtr   = d_nodeOwnership.data();
        const RealType* phPtr   = phi.data();
        RealType* outPtr        = outAcc.data();
        thrust::for_each(thrust::device,
            thrust::counting_iterator<size_t>(0),
            thrust::counting_iterator<size_t>(s.nodeCount),
            [pinDof, maskPtr, dofPtr, ownPtr, phPtr, outPtr, numOwnedDofs] __device__ (size_t i) {
                if (ownPtr[i] != 1) return;
                int dof = dofPtr[i];
                if (dof < 0 || dof >= numOwnedDofs) return;
                bool flagged = (pinDof >= 0 && dof == pinDof) ||
                               (maskPtr != nullptr && maskPtr[dof] != 0);
                if (flagged) outPtr[i] = phPtr[i];
            });
        cudaDeviceSynchronize();
    }
}

// Plain Euclidean dot over owned nodes (CG operates on un-normalized acc form).
template<typename RealType>
RealType ownedDot(const cstone::DeviceVector<RealType>& a,
                  const cstone::DeviceVector<RealType>& b,
                  const cstone::DeviceVector<int>& d_nodeToDof,
                  const uint8_t* d_ownership,
                  size_t numNodes)
{
    const RealType* aPtr = a.data();
    const RealType* bPtr = b.data();
    const int* dofPtr    = d_nodeToDof.data();
    RealType localSum = mars::transformReduce(thrust::counting_iterator<size_t>(0),
        thrust::counting_iterator<size_t>(numNodes),
        [aPtr, bPtr, dofPtr, d_ownership] __device__ (size_t i) -> RealType {
            if (d_ownership[i] != 1 || dofPtr[i] < 0) return RealType(0);
            return aPtr[i] * bPtr[i];
        }, RealType(0), thrust::plus<RealType>());
    RealType globalSum = 0;
    auto mpiType = std::is_same_v<RealType, double> ? MPI_DOUBLE : MPI_FLOAT;
    MPI_Allreduce(&localSum, &globalSum, 1, mpiType, MPI_SUM, MPI_COMM_WORLD);
    return globalSum;
}

// out = a + alpha * b on owned nodes only (ghosts untouched).
template<typename RealType>
__global__ void axpyOwnedKernel(RealType* out, const RealType* a, const RealType* b,
                                RealType alpha,
                                const int* nodeToDof, const uint8_t* ownership,
                                size_t numNodes)
{
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= numNodes) return;
    if (ownership[i] != 1 || nodeToDof[i] < 0) return;
    out[i] = a[i] + alpha * b[i];
}

// DDT pressure RHS: b = -coef * divAccNode  (coef = rho/dt).
// Sign comes from the projection algebra. D^T as written
// (applyDivTransposePerNodeKernel: same-sign 0.5*(p[L]-p[R])*A to both L,R)
// integrates to  D^T p ~ -V * grad(p)  so  M^{-1} D^T ~ -grad. The corrector
// u^{n+1} = u** - (dt/rho) * gradPhiq  with gradPhiq = M^{-1} D^T phi  then
// adds  +(dt/rho) grad(phi) to u**. Closing  D u^{n+1} = D u** + (dt/rho) A phi
// to zero requires  A phi = -(rho/dt) D u**, i.e. RHS has negative sign.
// Same magnitude/sign convention as the K-path's buildPressureRhsKernel.
template<typename RealType>
__global__ void buildPressureRhsDDTKernel(const RealType* divAccNode,
                                          const int* nodeToDof,
                                          const uint8_t* ownership,
                                          RealType coef, RealType* rhsNode,
                                          size_t numNodes)
{
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= numNodes) return;
    if (ownership[i] != 1 || nodeToDof[i] < 0) { rhsNode[i] = RealType(0); return; }
    // Confirmed by sign-discrimination test (mars_amr_ddt.cu --test=sign):
    // A models the standard -Laplacian (all three axes give (A*phi)/V_i ~ -2
    // for phi=coord^2). Closing the projection D u^{n+1}=0 with corrector
    // u = u** - (dt/rho) grad(phi) requires A phi = -(rho/dt) D u**.
    rhsNode[i] = -coef * divAccNode[i];
}

// Unpreconditioned matrix-free CG for (D M^{-1} D^T) phi = b. Returns iters
// at convergence, -2 on max-iter. Mirrors runCgTest from mars_amr_ddt.cu
// byte-for-byte (rho on <r,r>, convergence on sqrt(rho)=|r|, owned-only dots).
// Pin/mask handling: b[i]=0 at every Dirichlet-pressure DOF (cavity single
// pin or channel outflow mask), matching the SpMV's identity-row rule
// out[i]=phi[i] at those slots. A production version adds Jacobi/AMG.
template<typename KeyType, typename RealType, typename ElementTag = HexTag>
int solvePressureDDT(NSStepper<KeyType, RealType, ElementTag>& s,
                     cstone::DeviceVector<RealType>& b_node,
                     cstone::DeviceVector<RealType>& phi_node)
{
    const auto& d_nodeOwnership = s.ownershipMap();
    const int nodeBlocks = (s.nodeCount + s.blockSize - 1) / s.blockSize;

    cstone::DeviceVector<RealType> r(s.nodeCount, RealType(0));
    cstone::DeviceVector<RealType> p(s.nodeCount, RealType(0));
    cstone::DeviceVector<RealType> Ap(s.nodeCount, RealType(0));
    cstone::DeviceVector<RealType> z(s.nodeCount, RealType(0));   // M^-1 r
    cstone::DeviceVector<RealType> gx(s.nodeCount, RealType(0));
    cstone::DeviceVector<RealType> gy(s.nodeCount, RealType(0));
    cstone::DeviceVector<RealType> gz(s.nodeCount, RealType(0));

    // Jacobi preconditioning is ON by default. Two earlier session bugs masked
    // its correctness; both are now fixed:
    //   1. The per-element scatter loop-bound double-count (FIXED in this
    //      session): used to make the matrix-free operator disagree with the
    //      assembled s.d_valuesDDT at rank-boundary nodes, so the cached diag
    //      didn't match what CG saw.
    //   2. The cavity pin-row diag mismatch (FIXED in the setup-time cache
    //      build): matrix-free applyDDTPerNode enforces identity (diag=1) at
    //      the pin, but enforcePinRowKeepDiagKernel keeps the assembled value
    //      (~0.04) in s.d_valuesDDT. The cache build now overrides the pin
    //      slot to 1.0 so Jacobi z[pin] = r[pin]/1.0 matches the operator.
    // With both fixes in, Jacobi PCG should converge in ~30-60 iters on cube16
    // cavity (vs un-precond 104) and ~400-700 iters on the wing 15M-hex (vs
    // un-precond stalling at 1e-3 after 20k). Env MARS_DDT_NO_JACOBI=1 opts
    // OUT for diagnostic A/B against the un-precond baseline.
    bool useJacobi = (s.d_diagDDT.size() == static_cast<size_t>(s.numOwnedDofs)
                      && s.numOwnedDofs > 0);
    {
        const char* ev = std::getenv("MARS_DDT_NO_JACOBI");
        if (ev && std::string(ev) != "0") useJacobi = false;
    }
    if (s.rank == 0)
    {
        static bool printedOnce = false;
        if (!printedOnce)
        {
            std::cout << "[cg-ddt] preconditioner = "
                      << (useJacobi
                          ? (std::is_same_v<ElementTag, TetTag>
                             ? "Jacobi (diag from s.d_diagDDT; matrix-free area+mass)"
                             : "Jacobi (diag from s.d_diagDDT; extracted from assembled s.d_valuesDDT)")
                          : "NONE (un-precond)")
                      << "\n";
            if (useJacobi)
            {
                // One-shot diag range print so we see what we're dividing by.
                auto dp = thrust::device_pointer_cast(s.d_diagDDT.data());
                auto mm = thrust::minmax_element(thrust::device, dp,
                                                  dp + s.numOwnedDofs);
                RealType dmin = 0, dmax = 0;
                cudaMemcpy(&dmin, thrust::raw_pointer_cast(&*mm.first),  sizeof(RealType), cudaMemcpyDeviceToHost);
                cudaMemcpy(&dmax, thrust::raw_pointer_cast(&*mm.second), sizeof(RealType), cudaMemcpyDeviceToHost);
                std::cout << "[cg-ddt] cached diag range on rank 0: ["
                          << dmin << ", " << dmax << "]\n";
                // A constant diagonal carries no per-DOF scaling: Jacobi then
                // reduces to z = r / const, i.e. CG runs effectively
                // UN-preconditioned even though useJacobi==true. For tet this
                // means the matrix-free area+mass accumulator came back empty
                // (all zero -> floored to 1.0): check that d_areaVec and
                // d_massNode were populated before this build. Loud on purpose
                // so the "preconditioner present but useless" state is never
                // silent (it only shows up as a sluggish, high-iter solve).
                if (dmin == dmax)
                    std::cout << "[cg-ddt] WARNING: DDT Jacobi diagonal is CONSTANT ("
                              << dmin << ") -> no per-DOF preconditioning; CG will be slow. "
                              << (std::is_same_v<ElementTag, TetTag>
                                  ? "Tet matrix-free diag accumulator was empty/uniform."
                                  : "Assembled diag was empty/uniform.")
                              << "\n";
            }
            printedOnce = true;
        }
    }

    // Fresh start: phi = 0. With b[i]=0 at every pinned DOF and out[i]=phi[i]
    // in the SpMV, the pinned-row equation reads 0 = phi[i] => phi[i] stays 0.
    thrust::fill(thrust::device_pointer_cast(phi_node.data()),
                 thrust::device_pointer_cast(phi_node.data() + s.nodeCount), RealType(0));

    const int pinDof          = s.pressurePinDof;
    const uint8_t* maskPtr    = (s.d_isPressureBdryDof.size() > 0)
                                ? s.d_isPressureBdryDof.data() : nullptr;
    if (pinDof >= 0 || maskPtr != nullptr)
    {
        const int  numOwnedDofs = s.numOwnedDofs;
        const int* dofPtr       = s.d_node_to_dof.data();
        const uint8_t* ownPtr   = d_nodeOwnership.data();
        RealType* bPtr          = b_node.data();
        // FIX B (pump --pump-dp>0): this is the PRODUCTION pump path. The masked
        // row is an identity row (out=phi in applyDDTPerNode below), so the
        // rhs=0 default would freeze phi=0 -> p^{n+1}=p^n, killing the
        // inlet->outlet gradient. Lift instead: b[i]=target-p^n -> phi=target-p^n
        // -> p^{n+1}=target EXACTLY (steady clamp, not an additive ramp).
        const bool lift         = ((s.pumpDp > RealType(0) || s.outletPressureLift)
                                   && s.d_pPhiTargetDof.size() == (size_t)numOwnedDofs);
        const RealType* tgtPtr  = lift ? s.d_pPhiTargetDof.data() : nullptr;
        const RealType* pPtr    = lift ? s.d_p.data() : nullptr;
        thrust::for_each(thrust::device,
            thrust::counting_iterator<size_t>(0),
            thrust::counting_iterator<size_t>(s.nodeCount),
            [pinDof, maskPtr, dofPtr, ownPtr, bPtr, numOwnedDofs,
             lift, tgtPtr, pPtr] __device__ (size_t i) {
                if (ownPtr[i] != 1) return;
                int dof = dofPtr[i];
                if (dof < 0 || dof >= numOwnedDofs) return;
                bool flagged = (pinDof >= 0 && dof == pinDof) ||
                               (maskPtr != nullptr && maskPtr[dof] != 0);
                if (!flagged) return;
                bPtr[i] = lift ? (tgtPtr[dof] - pPtr[i]) : RealType(0);
            });
        cudaDeviceSynchronize();
    }

    // r = b - A*phi  (phi=0 so r = b on owned slots). z = M^-1 r. p = z.
    thrust::copy(thrust::device_pointer_cast(b_node.data()),
                 thrust::device_pointer_cast(b_node.data() + s.nodeCount),
                 thrust::device_pointer_cast(r.data()));
    if (useJacobi)
    {
        jacobiPrecondNodeKernel<RealType><<<nodeBlocks, s.blockSize>>>(
            r.data(), s.d_diagDDT.data(),
            s.d_node_to_dof.data(), d_nodeOwnership.data(),
            s.diagDDTEpsClip, z.data(), s.nodeCount);
        cudaDeviceSynchronize();
    }
    else
    {
        thrust::copy(thrust::device_pointer_cast(r.data()),
                     thrust::device_pointer_cast(r.data() + s.nodeCount),
                     thrust::device_pointer_cast(z.data()));
    }
    thrust::copy(thrust::device_pointer_cast(z.data()),
                 thrust::device_pointer_cast(z.data() + s.nodeCount),
                 thrust::device_pointer_cast(p.data()));

    // rho = (r, z): preconditioned inner product drives alpha/beta.
    // Convergence check still uses the Euclidean residual |r| so the tolerance
    // semantics match the un-preconditioned baseline and the K-path numbers.
    RealType rho_old = ownedDot<RealType>(r, z, s.d_node_to_dof,
                                          d_nodeOwnership.data(), s.nodeCount);
    RealType rr0     = ownedDot<RealType>(r, r, s.d_node_to_dof,
                                          d_nodeOwnership.data(), s.nodeCount);
    RealType r0_norm = std::sqrt(rr0);
    // Diagnostic capture (every step, regardless of the gated per-iter print):
    // |r0| is the pressure RHS magnitude; lastPressResid starts at the not-yet-
    // iterated ratio 1 and is overwritten with the latest |r|/|r0| in the loop.
    s.lastPressR0    = r0_norm;
    s.lastPressResid = RealType(1);
    if (r0_norm < std::numeric_limits<RealType>::min()) { s.lastPressResid = RealType(0); return 0; }
    const RealType absTol = s.tolerance * r0_norm;

    int iters = -2;
    // Live progress every N CG iterations on rank 0 so large-mesh runs show
    // residual-decay rate instead of going silent for minutes. Each line
    // prints |r|/|r0| so the user can extrapolate iters-to-convergence.
    // liveEvery: print |r|/|r0| every N iters on rank 0. Default 100 for
    // maxIter>=500 (cube/wing scale), 25 for smaller runs. Env override
    // MARS_DDT_CG_PRINT_EVERY=N forces N (useful on wing to see whether the
    // solve is making progress without waiting for 100 SpMVs to elapse, which
    // at 4M owned DOFs on H100 can be tens of seconds per print interval).
    int liveEvery = (s.maxIter >= 500) ? 100 : 25;
    {
        const char* ev = std::getenv("MARS_DDT_CG_PRINT_EVERY");
        if (ev)
        {
            int v = std::atoi(ev);
            if (v > 0) liveEvery = v;
        }
    }
    for (int it = 0; it < s.maxIter; ++it)
    {
        // Ghost slots of p must be valid: A's D^T reads p[L],p[R] at every face.
        s.domain.exchangeNodeHalo(p);
        applyDDTPerNode<KeyType, RealType, ElementTag>(s, p, Ap, gx, gy, gz);

        RealType pAp = ownedDot<RealType>(p, Ap, s.d_node_to_dof,
                                          d_nodeOwnership.data(), s.nodeCount);
        if (pAp <= RealType(0)) { iters = -2; break; }
        RealType alpha = rho_old / pAp;

        axpyOwnedKernel<RealType><<<nodeBlocks, s.blockSize>>>(
            phi_node.data(), phi_node.data(), p.data(), alpha,
            s.d_node_to_dof.data(), d_nodeOwnership.data(), s.nodeCount);
        axpyOwnedKernel<RealType><<<nodeBlocks, s.blockSize>>>(
            r.data(), r.data(), Ap.data(), -alpha,
            s.d_node_to_dof.data(), d_nodeOwnership.data(), s.nodeCount);
        cudaDeviceSynchronize();

        // Convergence on the Euclidean residual; alpha/beta on the
        // preconditioned (r,z) inner product. Equivalent to un-precond CG when
        // z == r (the useJacobi=false fallback path).
        RealType rr_new  = ownedDot<RealType>(r, r, s.d_node_to_dof,
                                              d_nodeOwnership.data(), s.nodeCount);
        // Keep the diagnostic resid current on every iter (the print below is
        // gated; this store is not, so lastPressResid is the true exit ratio).
        s.lastPressResid = std::sqrt(rr_new) / std::max(r0_norm, std::numeric_limits<RealType>::min());
        if (s.rank == 0 && (it == 0 || (it + 1) % liveEvery == 0))
        {
            std::cout << "    [cg-ddt] iter " << std::setw(6) << (it + 1)
                      << "  |r|/|r0| = " << std::scientific << std::setprecision(3)
                      << s.lastPressResid
                      << std::defaultfloat << "\n" << std::flush;
        }
        if (std::sqrt(rr_new) < absTol) { iters = it + 1; break; }
        // z = M^-1 r (or z := r if no preconditioner).
        if (useJacobi)
        {
            jacobiPrecondNodeKernel<RealType><<<nodeBlocks, s.blockSize>>>(
                r.data(), s.d_diagDDT.data(),
                s.d_node_to_dof.data(), d_nodeOwnership.data(),
                s.diagDDTEpsClip, z.data(), s.nodeCount);
            cudaDeviceSynchronize();
        }
        else
        {
            thrust::copy(thrust::device_pointer_cast(r.data()),
                         thrust::device_pointer_cast(r.data() + s.nodeCount),
                         thrust::device_pointer_cast(z.data()));
        }
        RealType rho_new = ownedDot<RealType>(r, z, s.d_node_to_dof,
                                              d_nodeOwnership.data(), s.nodeCount);
        RealType beta    = rho_new / rho_old;
        // p = z + beta * p   (un-precond reduces to p = r + beta*p when z=r).
        axpyOwnedKernel<RealType><<<nodeBlocks, s.blockSize>>>(
            p.data(), z.data(), p.data(), beta,
            s.d_node_to_dof.data(), d_nodeOwnership.data(), s.nodeCount);
        cudaDeviceSynchronize();

        // (Inner-loop ortho-projection was tried here based on the
        // Nek5000/MFEM/PETSc pattern but caused immediate divergence in
        // this codebase. Most likely cause: the per-node CG vector `p`
        // includes ghost slots that are not yet halo-synced when the mean
        // is computed, biasing the projection. Disabled; outer-loop
        // broadcasts at all 4 sync points are the working path. See
        // TGV_HANDOFF.md for the full diagnosis and the next-session plan
        // to do this correctly (mass-weighted mean, owned-only, separate
        // halo sync per iter).)
        rho_old = rho_new;
    }

    s.domain.exchangeNodeHalo(phi_node);
    return iters;
}

// Negate three per-node vectors in place on owned DOFs only. Used when the
// gradient was produced by applyDivTransposePerNodeKernel (which integrates
// to -V*grad), so after normalize we have -grad; flipping the sign here makes
// the result a true +grad that predictor/corrector kernels (which subtract
// dt/rho * grad) can consume without their own sign awareness. Ghost slots
// are zeroed -- caller does a forward halo if needed.
template<typename RealType>
__global__ void negateThreeOwnedKernel(RealType* gx, RealType* gy, RealType* gz,
                                       const int* nodeToDof, const uint8_t* ownership,
                                       size_t numNodes)
{
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= numNodes) return;
    if (ownership[i] != 1) { gx[i] = gy[i] = gz[i] = RealType(0); return; }
    int dof = nodeToDof[i];
    if (dof < 0) { gx[i] = gy[i] = gz[i] = RealType(0); return; }
    gx[i] = -gx[i];
    gy[i] = -gy[i];
    gz[i] = -gz[i];
}

// =============================================================================
// Periodic post-scatter helper. Single-rank: gated intra-rank kernel is a
// no-op because the DOF collapse aliased nodeToDof[slave]=nodeToDof[master],
// so per-DOF accumulators already merged. Multi-rank periodic: the gated
// intra-rank kernel handles same-rank pairs (where the local-master-collapse
// hit); the cross-rank pair sum bridges pairs whose master is owned on a
// remote rank.
//
// Pre-condition: d_field is per-NODE (size = nodeCount). Caller has scattered
// owned-element contributions onto all 8 corners and (optionally) run
// reverseExchangeNodeHaloAdd to fold standard cross-rank ghost contributions
// back to owners.
// =============================================================================
template<typename KeyType, typename RealType, typename ElementTag = HexTag>
inline void maybePeriodicSum(NSStepper<KeyType, RealType, ElementTag>& s,
                             cstone::DeviceVector<RealType>& d_field)
{
    if (s.bcKind != NSStepper<KeyType, RealType, ElementTag>::BCKind::Periodic) return;
    if (s.periodicMap == nullptr) return;

    const auto& d_own = s.domain.getNodeOwnershipMap();
    size_t nNodes = d_field.size();
    int blk = 256, grd = int((nNodes + blk - 1) / blk);

    // (a) Gated intra-rank pair sum. Same-rank pairs: master += slave (atomic),
    // slave=0. Cross-rank pairs (own[master]!=1): no-op.
    mars::fem::periodicPairSumKernel<RealType><<<grd, blk>>>(
        s.periodicMap->d_periodicPartner.data(),
        d_own.data(), nNodes, d_field.data());
    cudaDeviceSynchronize();

    // (b) Cross-rank pair sum. No-op when peers_ empty.
    if (s.numRanks > 1)
    {
        mars::fem::crossRankPeriodicPairSum<KeyType, RealType>(
            *s.periodicMap, d_field);
    }
}

// =============================================================================
// Diagnostic helpers used by the sub-steps below. RMS of a 3-vector magnitude
// and max of |scalar| over owned interior DOFs (boundary skipped because lid
// Dirichlet picks up an artificial step). Defined above the step routines so
// they are visible at template instantiation time.
// =============================================================================
template<typename KeyType, typename RealType, typename ElementTag = HexTag>
RealType rmsOwnedInterior3(NSStepper<KeyType, RealType, ElementTag>& s,
                            const cstone::DeviceVector<RealType>& d_gx,
                            const cstone::DeviceVector<RealType>& d_gy,
                            const cstone::DeviceVector<RealType>& d_gz)
{
    const auto& d_nodeOwnership = s.ownershipMap();
    const uint8_t* ownPtr = d_nodeOwnership.data();
    const int* dofPtr     = s.d_node_to_dof.data();
    const uint8_t* bnd    = s.d_isBdryDof.data();
    const uint8_t* pmask  = (s.d_isPressureBdryDof.size() > 0)
                            ? s.d_isPressureBdryDof.data() : nullptr;
    const RealType* gxP   = d_gx.data();
    const RealType* gyP   = d_gy.data();
    const RealType* gzP   = d_gz.data();
    RealType locSumSq = mars::transformReduce(thrust::counting_iterator<size_t>(0),
        thrust::counting_iterator<size_t>(s.nodeCount),
        [ownPtr, dofPtr, bnd, pmask, gxP, gyP, gzP] __device__ (size_t i) -> RealType {
            if (ownPtr[i] != 1) return RealType(0);
            int dof = dofPtr[i];
            if (dof < 0 || bnd[dof])             return RealType(0);
            if (pmask != nullptr && pmask[dof])  return RealType(0);
            RealType gx = gxP[i], gy = gyP[i], gz = gzP[i];
            return gx*gx + gy*gy + gz*gz;
        }, RealType(0), thrust::plus<RealType>());
    long long locCnt = mars::transformReduce(thrust::counting_iterator<size_t>(0),
        thrust::counting_iterator<size_t>(s.nodeCount),
        [ownPtr, dofPtr, bnd, pmask] __device__ (size_t i) -> long long {
            if (ownPtr[i] != 1) return 0LL;
            int dof = dofPtr[i];
            if (dof < 0 || bnd[dof])             return 0LL;
            if (pmask != nullptr && pmask[dof])  return 0LL;
            return 1LL;
        }, 0LL, thrust::plus<long long>());
    auto mpiType = std::is_same_v<RealType, double> ? MPI_DOUBLE : MPI_FLOAT;
    RealType gSum = 0;
    long long gCnt = 0;
    MPI_Allreduce(&locSumSq, &gSum, 1, mpiType,       MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(&locCnt,   &gCnt, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
    return (gCnt > 0) ? std::sqrt(gSum / RealType(gCnt)) : RealType(0);
}

template<typename KeyType, typename RealType, typename ElementTag>
inline void buildVmsFluxCtx(NSStepper<KeyType, RealType, ElementTag>& s, RealType dt, RealType rho,
                            VmsFluxCtx<RealType>& c)
{
    if constexpr (!std::is_same_v<ElementTag, TetTag>) { return; }
    else
    {
        const bool     bdf2 = (s.useBdf2 && s.bdfStep >= 1 && s.d_valuesVel_bdf2.size() > 0);
        const RealType dtE  = bdf2 ? (RealType(2) * dt / RealType(3)) : dt;
        c.dtEff     = dtE;
        c.bdf2      = bdf2;
        c.keepSmooth = (std::getenv("MARS_VMS_COMPACT_ONLY") == nullptr);
        c.tauScalar = s.rhieChowTau > RealType(0) ? s.rhieChowTau : dtE / rho;

        c.Gx.resize(s.nodeCount); c.Gy.resize(s.nodeCount); c.Gz.resize(s.nodeCount);
        thrust::copy(thrust::device, thrust::device_pointer_cast(s.d_gradPx.data()), thrust::device_pointer_cast(s.d_gradPx.data() + s.d_gradPx.size()), thrust::device_pointer_cast(c.Gx.data()));
        thrust::copy(thrust::device, thrust::device_pointer_cast(s.d_gradPy.data()), thrust::device_pointer_cast(s.d_gradPy.data() + s.d_gradPy.size()), thrust::device_pointer_cast(c.Gy.data()));
        thrust::copy(thrust::device, thrust::device_pointer_cast(s.d_gradPz.data()), thrust::device_pointer_cast(s.d_gradPz.data() + s.d_gradPz.size()), thrust::device_pointer_cast(c.Gz.data()));
        s.domain.exchangeNodeHalo(c.Gx);
        s.domain.exchangeNodeHalo(c.Gy);
        s.domain.exchangeNodeHalo(c.Gz);

        // The same per-node D the step itself builds, including the relax_u fold -- read the
        // ACTIVE momentum diagonal, which under BDF2 is 3M/(2dt).
        if (std::getenv("MARS_VMS_GLOBAL_TAU") == nullptr)
        {
            c.tauNode.resize(s.nodeCount);
            int nB = int((s.nodeCount + s.blockSize - 1) / s.blockSize);
            if (nB > 0)
            {
                buildVmsNodalTauKernel<RealType><<<nB, s.blockSize>>>(
                    s.d_diagPtr.data(),
                    (bdf2 ? s.d_valuesVel_bdf2.data() : s.d_valuesVel.data()),
                    s.d_node_to_dof.data(), s.d_mass.data(), rho, c.tauScalar,
                    c.tauNode.data(), s.nodeCount, s.numOwnedDofs);
                cudaDeviceSynchronize();
            }
            s.domain.exchangeNodeHalo(c.tauNode);
            if (s.relaxU > RealType(0) && s.relaxU < RealType(1))
                thrust::transform(thrust::device, thrust::device_pointer_cast(c.tauNode.data()), thrust::device_pointer_cast(c.tauNode.data() + c.tauNode.size()),
                                  thrust::device_pointer_cast(c.tauNode.data()),
                                  [a = s.relaxU] __device__(RealType v) { return a * v; });
        }
        else c.tauNode.resize(0);
        c.valid = true;
    }
}

// RMS of a scalar per-node field over interior owned DOFs (skip velocity-
// Dirichlet AND pressure-Dirichlet DOFs). Complements maxOwnedInteriorAbs:
// max is dominated by 1-cell ring next to Dirichlet pressure outflow; RMS
// averages it down so the bulk-interior divergence is visible.
template<typename KeyType, typename RealType, typename ElementTag = HexTag>
RealType rmsOwnedInterior1(NSStepper<KeyType, RealType, ElementTag>& s,
                            const cstone::DeviceVector<RealType>& d_q)
{
    const auto& d_nodeOwnership = s.ownershipMap();
    const uint8_t* ownPtr = d_nodeOwnership.data();
    const int* dofPtr     = s.d_node_to_dof.data();
    const uint8_t* bnd    = s.d_isBdryDof.data();
    const uint8_t* pmask  = (s.d_isPressureBdryDof.size() > 0)
                            ? s.d_isPressureBdryDof.data() : nullptr;
    const RealType* qP    = d_q.data();
    RealType locSumSq = mars::transformReduce(thrust::counting_iterator<size_t>(0),
        thrust::counting_iterator<size_t>(s.nodeCount),
        [ownPtr, dofPtr, bnd, pmask, qP] __device__ (size_t i) -> RealType {
            if (ownPtr[i] != 1) return RealType(0);
            int dof = dofPtr[i];
            if (dof < 0 || bnd[dof])             return RealType(0);
            if (pmask != nullptr && pmask[dof])  return RealType(0);
            RealType q = qP[i];
            return q * q;
        }, RealType(0), thrust::plus<RealType>());
    long long locCnt = mars::transformReduce(thrust::counting_iterator<size_t>(0),
        thrust::counting_iterator<size_t>(s.nodeCount),
        [ownPtr, dofPtr, bnd, pmask] __device__ (size_t i) -> long long {
            if (ownPtr[i] != 1) return 0LL;
            int dof = dofPtr[i];
            if (dof < 0 || bnd[dof])             return 0LL;
            if (pmask != nullptr && pmask[dof])  return 0LL;
            return 1LL;
        }, 0LL, thrust::plus<long long>());
    auto mpiType = std::is_same_v<RealType, double> ? MPI_DOUBLE : MPI_FLOAT;
    RealType gSum = 0;
    long long gCnt = 0;
    MPI_Allreduce(&locSumSq, &gSum, 1, mpiType,       MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(&locCnt,   &gCnt, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
    return (gCnt > 0) ? std::sqrt(gSum / RealType(gCnt)) : RealType(0);
}

// Set the inlet velocity Dirichlet target to ramp * base (the full-strength snapshot).
// Walls have base target 0 so they stay 0; only inlet/extra nodes scale. Used by
// --source-ramp-steps for a gentle startup. Scales from the base every step (not
// cumulative) so it cannot drift.
template<typename KeyType, typename RealType, typename ElementTag = HexTag>
void rescaleInletVelocityTarget(NSStepper<KeyType, RealType, ElementTag>& s, RealType ramp)
{
    if (s.d_uTargetBase.size() != s.nodeCount) return;
    auto scale = [ramp] (const cstone::DeviceVector<RealType>& base,
                         cstone::DeviceVector<RealType>& tgt) {
        thrust::transform(thrust::device,
            thrust::device_pointer_cast(base.data()),
            thrust::device_pointer_cast(base.data()) + base.size(),
            thrust::device_pointer_cast(tgt.data()),
            [ramp] __device__ (RealType b) { return b * ramp; });
    };
    scale(s.d_uTargetBase, s.d_uTarget);
    scale(s.d_vTargetBase, s.d_vTarget);
    scale(s.d_wTargetBase, s.d_wTarget);
}

// FIX-B pressure-head ramp: d_pPhiTargetDof = ramp * base. The base is pumpDp at
// the inlet face, 0 at the outlet -> scaling the whole array ramps the inlet head
// 0->pumpDp while the outlet stays 0. Mirrors rescaleInletVelocityTarget so a
// pressure-driven pump starts gently (an impulsive full head from rest shocks the
// explicit advection -> blowup, the dP=1e4 detonation we saw).
template<typename KeyType, typename RealType, typename ElementTag = HexTag>
void rescalePumpDpTarget(NSStepper<KeyType, RealType, ElementTag>& s, RealType ramp)
{
    if (s.d_pPhiTargetDofBase.size() != s.d_pPhiTargetDof.size()
        || s.d_pPhiTargetDofBase.size() == 0) return;
    thrust::transform(thrust::device,
        thrust::device_pointer_cast(s.d_pPhiTargetDofBase.data()),
        thrust::device_pointer_cast(s.d_pPhiTargetDofBase.data()) + s.d_pPhiTargetDofBase.size(),
        thrust::device_pointer_cast(s.d_pPhiTargetDof.data()),
        [ramp] __device__ (RealType b) { return b * ramp; });
}

template<typename KeyType, typename RealType, typename ElementTag = HexTag>
RealType maxOwnedInteriorAbs(NSStepper<KeyType, RealType, ElementTag>& s,
                             const cstone::DeviceVector<RealType>& d_q)
{
    const auto& d_nodeOwnership = s.ownershipMap();
    const uint8_t* ownPtr = d_nodeOwnership.data();
    const int* dofPtr     = s.d_node_to_dof.data();
    const uint8_t* bnd    = s.d_isBdryDof.data();
    const uint8_t* pmask  = (s.d_isPressureBdryDof.size() > 0)
                            ? s.d_isPressureBdryDof.data() : nullptr;
    const RealType* qP    = d_q.data();
    RealType locMax = mars::transformReduce(thrust::counting_iterator<size_t>(0),
        thrust::counting_iterator<size_t>(s.nodeCount),
        [ownPtr, dofPtr, bnd, pmask, qP] __device__ (size_t i) -> RealType {
            if (ownPtr[i] != 1) return RealType(0);
            int dof = dofPtr[i];
            if (dof < 0 || bnd[dof])             return RealType(0);
            if (pmask != nullptr && pmask[dof])  return RealType(0);
            return fabs(qP[i]);
        }, RealType(0), thrust::maximum<RealType>());
    auto mpiType = std::is_same_v<RealType, double> ? MPI_DOUBLE : MPI_FLOAT;
    RealType gMax = 0;
    MPI_Allreduce(&locMax, &gMax, 1, mpiType, MPI_MAX, MPI_COMM_WORLD);
    return gMax;
}

// True peak SPEED over owned interior nodes: sqrt(u^2+v^2+w^2) evaluated PER
// NODE, then maxed. Not the same as combining three independent per-component
// maxima -- those generally land on three DIFFERENT nodes, so their vector sum
// is an upper bound that exists nowhere in the domain (measured ~30% high on the
// pump). Same node filter as maxOwnedInteriorAbs so the two are comparable.
template<typename KeyType, typename RealType, typename ElementTag = HexTag>
RealType maxOwnedInteriorSpeed(NSStepper<KeyType, RealType, ElementTag>& s,
                               const cstone::DeviceVector<RealType>& d_u,
                               const cstone::DeviceVector<RealType>& d_v,
                               const cstone::DeviceVector<RealType>& d_w)
{
    const auto& d_nodeOwnership = s.ownershipMap();
    const uint8_t* ownPtr = d_nodeOwnership.data();
    const int* dofPtr     = s.d_node_to_dof.data();
    const uint8_t* bnd    = s.d_isBdryDof.data();
    const uint8_t* pmask  = (s.d_isPressureBdryDof.size() > 0)
                            ? s.d_isPressureBdryDof.data() : nullptr;
    const RealType* up = d_u.data();
    const RealType* vp = d_v.data();
    const RealType* wp = d_w.data();
    RealType locMax = mars::transformReduce(thrust::counting_iterator<size_t>(0),
        thrust::counting_iterator<size_t>(s.nodeCount),
        [ownPtr, dofPtr, bnd, pmask, up, vp, wp] __device__ (size_t i) -> RealType {
            if (ownPtr[i] != 1) return RealType(0);
            int dof = dofPtr[i];
            if (dof < 0 || bnd[dof])             return RealType(0);
            if (pmask != nullptr && pmask[dof])  return RealType(0);
            return sqrt(up[i]*up[i] + vp[i]*vp[i] + wp[i]*wp[i]);
        }, RealType(0), thrust::maximum<RealType>());
    auto mpiType = std::is_same_v<RealType, double> ? MPI_DOUBLE : MPI_FLOAT;
    RealType gMax = 0;
    MPI_Allreduce(&locMax, &gMax, 1, mpiType, MPI_MAX, MPI_COMM_WORLD);
    return gMax;
}

// =============================================================================
// runNsStep is composed of four sub-steps. They share NO state outside
// NSStepper; each can be invoked in isolation for unit testing (e.g. drive
// only runPressureSolveStep with a known velocity field to reproduce the
// DDT bug without setting up a full time loop).
//
// The sub-steps assume the previous one has left the relevant fields in a
// consistent (ghost-synced) state. runNsStep handles the chaining; isolated
// callers must do their own halo sync of inputs.
// =============================================================================

// Set to >0 to dump per-phase diagnostics for the first N calls. Declared here
// (before the predictor/corrector) so all step functions can read it.
static int g_nsDebugStepsLeft = 0;

template<typename KeyType, typename RealType, typename ElementTag = HexTag>
void runPredictorStep(NSStepper<KeyType, RealType, ElementTag>& s, RealType dt, RealType rho)
{
    const auto& d_nodeOwnership = s.ownershipMap();
    const auto& d_conn          = s.domain.getElementToNodeConnectivity();
    // connPtrs gives NodesPerElem pointers; c4..c7 stay nullptr for tet (the
    // templated Phase-1 kernels read c0..c3 only when ElementTag==TetTag).
    auto cp = connPtrs<ElementTag, KeyType>(d_conn);
    const KeyType* c0 = cp[0]; const KeyType* c1 = cp[1];
    const KeyType* c2 = cp[2]; const KeyType* c3 = cp[3];
    const KeyType* c4 = nullptr; const KeyType* c5 = nullptr;
    const KeyType* c6 = nullptr; const KeyType* c7 = nullptr;
    if constexpr (std::is_same_v<ElementTag, HexTag>) { c4 = cp[4]; c5 = cp[5]; c6 = cp[6]; c7 = cp[7]; }
    // OWNED-only per-element scatter (proven-green pattern, commit 5da5d6a).
    // Looping owned+halo here would DOUBLE-COUNT shared rank-boundary faces
    // because the halo element on this rank is the same physical element the
    // owning rank already scatters; reverseExchangeNodeHaloAdd then folds the
    // ghost-side contribution back to owner, giving 2x at shared faces and 4x
    // at shared corners.
    const size_t startElem = s.domain.startIndex();
    const size_t numLocal  = s.domain.localElementCount();
    const int nodeBlocks   = (s.nodeCount + s.blockSize - 1) / s.blockSize;
    const int eBlocks      = numLocal > 0 ? int((numLocal + s.blockSize - 1) / s.blockSize) : 0;
    const RealType invRho  = RealType(1) / rho;

    using AdvScheme = typename NSStepper<KeyType, RealType, ElementTag>::AdvScheme;
    // Semi-implicit advection replaces the whole explicit flux path, so the
    // Barth-Jespersen limiter prep (min/max scatter + 4 halo folds per
    // component) has nothing to feed and is skipped with it.
    const bool   bjMode  = (s.advScheme == AdvScheme::BarthJespersen) && !s.implicitAdvection;
    // Runtime mode passed to the flux kernel: 0=skew, 1=upwind, 2=Barth-Jespersen.
    const int    advMode = (s.advScheme == AdvScheme::Skew)   ? 0
                         : (s.advScheme == AdvScheme::Upwind) ? 1
                                                              : 2;

    s.domain.exchangeNodeHalo(s.d_u);
    s.domain.exchangeNodeHalo(s.d_v);
    s.domain.exchangeNodeHalo(s.d_w);
    s.domain.exchangeNodeHalo(s.d_p);

    // Periodic: re-broadcast master->slave for u, v, w, p at the START of
    // each step (before the predictor's grad p and advection scatters read
    // them). Across steps, even after the post-corrector broadcast and the
    // halo exchanges, slave-node values can drift slightly from master from
    // floating-point reduction ordering and the per-node implicit-diffusion
    // solve. If grad(p) and the advection mdot at periodic faces read
    // mismatched slave/master values, the discrete operator is asymmetric
    // and pressure-velocity coupling drifts -- the classic "pressure
    // doubles every 2-3 steps while KE stays flat" signature. Found by
    // multi-agent DDT-path audit (round 7).
    if (s.bcKind == NSStepper<KeyType, RealType, ElementTag>::BCKind::Periodic && s.periodicMap)
    {
        int blk = 256, grd = int((s.nodeCount + blk - 1) / blk);
        const int* d_partner = s.periodicMap->d_periodicPartner.data();
        size_t nN            = s.nodeCount;
        mars::fem::periodicBroadcastKernel<<<grd, blk>>>(d_partner, nN, s.d_u.data());
        mars::fem::periodicBroadcastKernel<<<grd, blk>>>(d_partner, nN, s.d_v.data());
        mars::fem::periodicBroadcastKernel<<<grd, blk>>>(d_partner, nN, s.d_w.data());
        mars::fem::periodicBroadcastKernel<<<grd, blk>>>(d_partner, nN, s.d_p.data());
        cudaDeviceSynchronize();
        s.domain.exchangeNodeHalo(s.d_u);
        s.domain.exchangeNodeHalo(s.d_v);
        s.domain.exchangeNodeHalo(s.d_w);
        s.domain.exchangeNodeHalo(s.d_p);
    }

    // grad p^n -> (d_gradPx, d_gradPy, d_gradPz). Default uses div^T (Path A);
    // --legacy-gradient falls back to the SCS-face gradient.
    {
        cstone::DeviceVector<RealType> d_gxAcc(s.nodeCount, RealType(0));
        cstone::DeviceVector<RealType> d_gyAcc(s.nodeCount, RealType(0));
        cstone::DeviceVector<RealType> d_gzAcc(s.nodeCount, RealType(0));
        // FEM-consistent grad(p^n) when the weak-form projection is on, so the
        // predictor body force uses the SAME gradient operator as the corrector
        // (a mixed pair would re-open the splitting gap the projection closes).
        const bool useFemGradP = s.useFemProjection && std::is_same_v<ElementTag, TetTag>;
        if (eBlocks > 0)
        {
            if (useFemGradP)
            {
                computeFemGradientTetKernel<KeyType, RealType><<<eBlocks, s.blockSize>>>(
                    c0, c1, c2, c3,
                    s.d_p.data(),
                    s.domain.getNodeX().data(), s.domain.getNodeY().data(), s.domain.getNodeZ().data(),
                    d_gxAcc.data(), d_gyAcc.data(), d_gzAcc.data(),
                    startElem, numLocal);
            }
            else if (s.useLegacyGradient)
            {
                computeGradientPerNodeKernel<KeyType, RealType, ElementTag><<<eBlocks, s.blockSize>>>(
                    c0, c1, c2, c3, c4, c5, c6, c7,
                    s.d_p.data(),
                    s.d_areaVec_x.data(), s.d_areaVec_y.data(), s.d_areaVec_z.data(),
                    d_gxAcc.data(), d_gyAcc.data(), d_gzAcc.data(),
                    startElem, numLocal);
            }
            else
            {
                applyDivTransposePerNodeKernel<KeyType, RealType, ElementTag><<<eBlocks, s.blockSize>>>(
                    c0, c1, c2, c3, c4, c5, c6, c7,
                    s.d_p.data(),
                    s.d_areaVec_x.data(), s.d_areaVec_y.data(), s.d_areaVec_z.data(),
                    d_gxAcc.data(), d_gyAcc.data(), d_gzAcc.data(),
                    startElem, numLocal);
            }
            cudaDeviceSynchronize();
        }
        s.domain.reverseExchangeNodeHaloAdd(d_gxAcc);
        s.domain.reverseExchangeNodeHaloAdd(d_gyAcc);
        s.domain.reverseExchangeNodeHaloAdd(d_gzAcc);
        maybePeriodicSum<KeyType, RealType, ElementTag>(s, d_gxAcc);
        maybePeriodicSum<KeyType, RealType, ElementTag>(s, d_gyAcc);
        maybePeriodicSum<KeyType, RealType, ElementTag>(s, d_gzAcc);
        normalizeGradientPerNodeKernel<RealType><<<nodeBlocks, s.blockSize>>>(
            d_gxAcc.data(), d_gyAcc.data(), d_gzAcc.data(),
            s.d_massNode.data(),
            s.d_node_to_dof.data(), d_nodeOwnership.data(),
            s.d_gradPx.data(), s.d_gradPy.data(), s.d_gradPz.data(),
            s.nodeCount);
        cudaDeviceSynchronize();
        // applyDivTransposePerNodeKernel integrates to -V*grad (so M^{-1} D^T p
        // produces -grad p, not +grad p). The predictor kernel expects gradPnq
        // = +grad p (it computes u* = u^n - dt*(...+ grad(p)/rho - ...)). The
        // corrector applies the same flip at line 4135. Without this flip the
        // pressure gradient is added with the wrong sign in the predictor,
        // which drives the divergence to grow by ~10x per step regardless of
        // pressure stabilization or time integrator. The FEM gradient is
        // already +grad p, so it skips the flip.
        if (!s.useLegacyGradient && !useFemGradP)
        {
            negateThreeOwnedKernel<RealType><<<nodeBlocks, s.blockSize>>>(
                s.d_gradPx.data(), s.d_gradPy.data(), s.d_gradPz.data(),
                s.d_node_to_dof.data(), d_nodeOwnership.data(), s.nodeCount);
            cudaDeviceSynchronize();
        }
        // g_i += (t_i - p_i) * a_o,i / V_i -- the outlet half of B = B_i + B_o.
        addOutletGradientTerm<KeyType, RealType, ElementTag>(
            s, s.d_p,
            (s.d_pTraceOutlet.size() == s.nodeCount ? s.d_pTraceOutlet.data() : nullptr),
            s.d_gradPx, s.d_gradPy, s.d_gradPz);
        // Face flux: the outlets' pressure enters through the closure (p_bar - p_i) A_b / V_i, not a
        // Dirichlet row (mars_face_flux.hpp).
        if (s.useFaceFlux)
        {
            const bool target = s.d_pPhiTargetDof.size() == size_t(s.numOwnedDofs);
            if (target)
            {
                // p_bar^n: the target of the last step (the first step: this one's, no change).
                if (s.d_faceFluxTargetPrev.size() != s.d_pPhiTargetDof.size()) s.d_faceFluxTargetPrev = s.d_pPhiTargetDof;
                s.d_faceFluxTargetDelta.resize(s.d_pPhiTargetDof.size());
                if (s.numOwnedDofs > 0)
                    thrust::transform(thrust::device, thrust::device_pointer_cast(s.d_pPhiTargetDof.data()),
                                      thrust::device_pointer_cast(s.d_pPhiTargetDof.data() + s.numOwnedDofs),
                                      thrust::device_pointer_cast(s.d_faceFluxTargetPrev.data()),
                                      thrust::device_pointer_cast(s.d_faceFluxTargetDelta.data()), thrust::minus<RealType>());
            }
            faceFluxCloseGradient<KeyType, RealType, ElementTag>(s, s.d_p.data(), target ? s.d_faceFluxTargetPrev.data() : nullptr,
                                                                 s.d_gradPx, s.d_gradPy, s.d_gradPz);
        }
        s.lastGradPRms = rmsOwnedInterior3<KeyType, RealType, ElementTag>(
            s, s.d_gradPx, s.d_gradPy, s.d_gradPz);
    }

    // Picard (--picard>1): the ADVECTION half of the predictor evaluates at the
    // CURRENT ITERATE u**, not u^n -- gradients, limiter and flux all move. The
    // BDF time term deliberately stays at u^n: that is the whole point of
    // deferred correction, only the flux goes to the new level. Flag off ->
    // these alias u^n and the path is byte-identical.
    const bool picardIter = s.picardAdvAtIterate
                            && s.d_uStarStar.size() == s.nodeCount
                            && s.d_vStarStar.size() == s.nodeCount
                            && s.d_wStarStar.size() == s.nodeCount;
    auto& advFieldU = picardIter ? s.d_uStarStar : s.d_u;
    auto& advFieldV = picardIter ? s.d_vStarStar : s.d_v;
    auto& advFieldW = picardIter ? s.d_wStarStar : s.d_w;

    // Node coords for the Barth-Jespersen midpoint reconstruction. Always valid
    // (read by the BJ flux branch and the limiter); cheap to fetch.
    const auto& d_bjNodeX = s.domain.getNodeX();
    const auto& d_bjNodeY = s.domain.getNodeY();
    const auto& d_bjNodeZ = s.domain.getNodeZ();

    // ---- Barth-Jespersen pre-pass: node velocity gradients ----
    // Only when advScheme==BarthJespersen; skew/upwind pay zero cost. Build the
    // per-component node gradient grad(q) = (1/V_i) sum_f q_face*A_f exactly like
    // the grad(p) block above (SCS-face scatter -> reverse-halo SUM -> periodic
    // sum -> normalize by lumped mass), then forward-exchange so ghosts carry the
    // owner gradient. The per-component min/max and limiter phi are computed
    // inside runPredictor (they depend on qN and this gradient).
    if (bjMode)
    {
        // Lazy-allocate the 9 gradient fields + 3 scratch buffers once.
        if (s.d_gradUx.size() != s.nodeCount)
        {
            s.d_gradUx.resize(s.nodeCount); s.d_gradUy.resize(s.nodeCount); s.d_gradUz.resize(s.nodeCount);
            s.d_gradVx.resize(s.nodeCount); s.d_gradVy.resize(s.nodeCount); s.d_gradVz.resize(s.nodeCount);
            s.d_gradWx.resize(s.nodeCount); s.d_gradWy.resize(s.nodeCount); s.d_gradWz.resize(s.nodeCount);
            s.d_bjQmin.resize(s.nodeCount); s.d_bjQmax.resize(s.nodeCount); s.d_bjPhi.resize(s.nodeCount);
        }

        // Green-Gauss node gradient grad(q) = (1/V_i) sum_f q_face*A_f, same
        // pattern as grad(p): SCS-face scatter -> reverse-halo SUM -> periodic
        // sum -> normalize by lumped mass -> forward-exchange so ghosts carry the
        // owner gradient. (An edge-stencil LSQ gradient was tried; it did NOT
        // change the multi-rank behaviour -- the blow-up was an explicit-BJ+EXT2
        // CFL limit, not a gradient-stencil issue -- so the cheaper Green-Gauss
        // form is kept.)
        auto computeNodeGradient = [&] (cstone::DeviceVector<RealType>& qField,
                                        cstone::DeviceVector<RealType>& gx,
                                        cstone::DeviceVector<RealType>& gy,
                                        cstone::DeviceVector<RealType>& gz)
        {
            cstone::DeviceVector<RealType> d_gxAcc(s.nodeCount, RealType(0));
            cstone::DeviceVector<RealType> d_gyAcc(s.nodeCount, RealType(0));
            cstone::DeviceVector<RealType> d_gzAcc(s.nodeCount, RealType(0));
            if (eBlocks > 0)
            {
                computeGradientPerNodeKernel<KeyType, RealType, ElementTag><<<eBlocks, s.blockSize>>>(
                    c0, c1, c2, c3, c4, c5, c6, c7,
                    qField.data(),
                    s.d_areaVec_x.data(), s.d_areaVec_y.data(), s.d_areaVec_z.data(),
                    d_gxAcc.data(), d_gyAcc.data(), d_gzAcc.data(),
                    startElem, numLocal);
                cudaDeviceSynchronize();
            }
            s.domain.reverseExchangeNodeHaloAdd(d_gxAcc);
            s.domain.reverseExchangeNodeHaloAdd(d_gyAcc);
            s.domain.reverseExchangeNodeHaloAdd(d_gzAcc);
            maybePeriodicSum<KeyType, RealType, ElementTag>(s, d_gxAcc);
            maybePeriodicSum<KeyType, RealType, ElementTag>(s, d_gyAcc);
            maybePeriodicSum<KeyType, RealType, ElementTag>(s, d_gzAcc);
            normalizeGradientPerNodeKernel<RealType><<<nodeBlocks, s.blockSize>>>(
                d_gxAcc.data(), d_gyAcc.data(), d_gzAcc.data(),
                s.d_massNode.data(),
                s.d_node_to_dof.data(), d_nodeOwnership.data(),
                gx.data(), gy.data(), gz.data(),
                s.nodeCount);
            cudaDeviceSynchronize();
            // Ghosts must carry the owner gradient: the BJ flux branch reads
            // grad_q[up] where up may be a ghost node on a rank boundary.
            s.domain.exchangeNodeHalo(gx);
            s.domain.exchangeNodeHalo(gy);
            s.domain.exchangeNodeHalo(gz);
        };

        computeNodeGradient(advFieldU, s.d_gradUx, s.d_gradUy, s.d_gradUz);
        computeNodeGradient(advFieldV, s.d_gradVx, s.d_gradVy, s.d_gradVz);
        computeNodeGradient(advFieldW, s.d_gradWx, s.d_gradWy, s.d_gradWz);
    }

    // Per-component advection scatter + predictor apply. Each scatter writes
    // into a PERSISTENT advection-accumulator (s.d_advU_n etc.) so it can be
    // reused as N(u^(n-1)) at step n+1 via EXT2 extrapolation. Predictor
    // dispatches on s.bdfStep: 0 = BDF1 (Chorin), >=1 = BDF2/EXT2.
    auto runPredictor = [&] (cstone::DeviceVector<RealType>& qN,
                              cstone::DeviceVector<RealType>& qNm1,
                              cstone::DeviceVector<RealType>& qStar,
                              cstone::DeviceVector<RealType>& advN,
                              cstone::DeviceVector<RealType>& advNm1,
                              cstone::DeviceVector<RealType>& gradPnq,
                              cstone::DeviceVector<RealType>& qTarget,
                              RealType bodyForce,
                              cstone::DeviceVector<RealType>& gradQx,
                              cstone::DeviceVector<RealType>& gradQy,
                              cstone::DeviceVector<RealType>& gradQz,
                              cstone::DeviceVector<RealType>& qAdv)
    {
        // Barth-Jespersen per-component limiter: neighbor min/max over edge
        // neighbors (owned scatter + reverse MIN/MAX fold for the cross-rank
        // ring), then phi. Must finish + be published to ghosts BEFORE the flux
        // kernel reads phi[up]/grad[up] (up may be a ghost on a rank boundary).
        if (bjMode)
        {
            bjSeedMinMaxKernel<RealType><<<nodeBlocks, s.blockSize>>>(
                qAdv.data(), s.d_bjQmin.data(), s.d_bjQmax.data(), s.nodeCount);
            cudaDeviceSynchronize();
            // Scatter over OWNED elements only. An owned boundary node's full
            // edge-neighbor ring is completed across ranks by the reverse
            // min/max fold below -- exactly as the gradient/divergence use the
            // reverse SUM fold. (Looping the cstone element halo here would
            // STILL miss corner-only off-rank neighbors, so it is both
            // insufficient and a double-count risk; the reverse fold is the
            // correct mechanism.)
            if (eBlocks > 0)
            {
                bjNeighborMinMaxScatterKernel<KeyType, RealType, ElementTag><<<eBlocks, s.blockSize>>>(
                    c0, c1, c2, c3, c4, c5, c6, c7,
                    qAdv.data(), s.d_bjQmin.data(), s.d_bjQmax.data(),
                    startElem, numLocal);
                cudaDeviceSynchronize();
            }
            // Reduce each owner's bounds across all ranks holding the node as a
            // ghost (MIN for qmin, MAX for qmax) -- this is the cross-rank
            // completion the forward exchange cannot do -- THEN publish the
            // complete owner bounds to ghosts. Without this fold the limiter is
            // too permissive at rank boundaries and the reconstruction overshoots
            // (multi-rank blow-up).
            s.domain.reverseExchangeNodeHaloMin(s.d_bjQmin);
            s.domain.reverseExchangeNodeHaloMax(s.d_bjQmax);
            s.domain.exchangeNodeHalo(s.d_bjQmin);
            s.domain.exchangeNodeHalo(s.d_bjQmax);

            bjSeedPhiKernel<RealType><<<nodeBlocks, s.blockSize>>>(s.d_bjPhi.data(), s.nodeCount);
            cudaDeviceSynchronize();
            if (eBlocks > 0)
            {
                bjLimiterScatterKernel<KeyType, RealType, ElementTag><<<eBlocks, s.blockSize>>>(
                    c0, c1, c2, c3, c4, c5, c6, c7,
                    qAdv.data(), s.d_bjQmin.data(), s.d_bjQmax.data(),
                    gradQx.data(), gradQy.data(), gradQz.data(),
                    d_bjNodeX.data(), d_bjNodeY.data(), d_bjNodeZ.data(),
                    s.d_bjPhi.data(), startElem, numLocal);
                cudaDeviceSynchronize();
            }
            // phi is a per-node MIN over incident faces; an owned boundary node's
            // off-rank faces are folded in with reverse-MIN, then published.
            s.domain.reverseExchangeNodeHaloMin(s.d_bjPhi);
            s.domain.exchangeNodeHalo(s.d_bjPhi);
        }

        // Compute current-step advection into advN.
        if (advN.size() != s.nodeCount) advN.resize(s.nodeCount);
        thrust::fill(thrust::device_pointer_cast(advN.data()),
                     thrust::device_pointer_cast(advN.data() + s.nodeCount),
                     RealType(0));
        // DOUBLE-COUNTING GUARD. With --implicit-advection the convection lives
        // in the velocity matrix as C(u^n), so the predictor must contribute
        // nothing: advN stays identically zero here, and the post-corrector
        // rotation copies that zero into advNm1, so the EXT2 blend
        // (2*advN - advNm1) is zero too. The predictor kernels below are left
        // untouched -- they just add zero.
        if (eBlocks > 0 && !s.implicitAdvection)
        {
            explicitAdvectionFluxScatterPerNodeKernel<KeyType, RealType, ElementTag><<<eBlocks, s.blockSize>>>(
                c0, c1, c2, c3, c4, c5, c6, c7,
                advFieldU.data(), advFieldV.data(), advFieldW.data(),
                qAdv.data(),
                s.d_areaVec_x.data(), s.d_areaVec_y.data(), s.d_areaVec_z.data(),
                advN.data(), startElem, numLocal,
                advMode,
                s.d_bjPhi.data(),
                gradQx.data(), gradQy.data(), gradQz.data(),
                d_bjNodeX.data(), d_bjNodeY.data(), d_bjNodeZ.data(),
                s.d_isOpenFaceNode.size() == s.nodeCount
                    ? s.d_isOpenFaceNode.data() : nullptr);
            cudaDeviceSynchronize();
        }
        if (!s.implicitAdvection)
        {
            s.domain.reverseExchangeNodeHaloAdd(advN);
            maybePeriodicSum<KeyType, RealType, ElementTag>(s, advN);
        }
        if (s.useDivCorrect && !s.implicitAdvection
            && s.advScheme != AdvScheme::Skew
            && s.d_divU.size() == s.nodeCount)
        {
            addDivCorrectionKernel<RealType><<<nodeBlocks, s.blockSize>>>(
                advN.data(), qAdv.data(), s.d_divU.data(),
                d_nodeOwnership.data(), s.nodeCount);
            cudaDeviceSynchronize();
        }

        // DIAGNOSTIC: owned-sum of the (folded) advection term. This is a
        // rank-count-INVARIANT physical quantity if the advection scatter +
        // reverse-fold is cross-rank-consistent. If sum(advN[owned]) differs on
        // 1 vs 4 ranks at the same step, the advection -- the unmeasured
        // predictor input -- is where the cross-rank inconsistency (div(u*) 17x)
        // enters. Owned-only sum; compare 1-rank vs 4-rank at the same step.
        if (g_nsDebugStepsLeft > 0)
        {
            const uint8_t* ownPtr = s.ownershipMap().data();
            const int* dofPtr     = s.d_node_to_dof.data();
            const RealType* aP    = advN.data();
            double locSum = mars::transformReduce(thrust::counting_iterator<size_t>(0),
                thrust::counting_iterator<size_t>(s.nodeCount),
                [ownPtr, dofPtr, aP] __device__ (size_t i) -> double {
                    if (ownPtr[i] != 1 || dofPtr[i] < 0) return 0.0;
                    return double(aP[i]);
                }, 0.0, thrust::plus<double>());
            double gSum = 0;
            MPI_Allreduce(&locSum, &gSum, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
            if (s.rank == 0)
                std::cout << "    [advN-sum] sum(advN[owned])=" << std::scientific
                          << std::setprecision(8) << gSum << std::defaultfloat
                          << " (rank-INVARIANT if advection is cross-rank-consistent)\n";
        }

        if (s.useBdf2 && s.bdfStep >= 1 && advNm1.size() == s.nodeCount)
        {
            applyPredictorBdf2PerNodeKernel<RealType><<<nodeBlocks, s.blockSize>>>(
                qStar.data(), qN.data(), qNm1.data(),
                advN.data(), advNm1.data(),
                gradPnq.data(), s.d_mass.data(), qTarget.data(),
                s.d_isBdryDof.data(),
                s.d_isOpenFaceNode.size() == s.nodeCount
                    ? s.d_isOpenFaceNode.data() : nullptr,
                s.d_node_to_dof.data(),
                d_nodeOwnership.data(),
                dt, invRho, bodyForce, s.nodeCount, s.numOwnedDofs);
        }
        else
        {
            applyPredictorPerNodeKernel<RealType><<<nodeBlocks, s.blockSize>>>(
                qStar.data(), qN.data(), advN.data(),
                gradPnq.data(), s.d_mass.data(), s.d_massNode.data(), qTarget.data(),
                s.d_isBdryDof.data(),
                s.d_isOpenFaceNode.size() == s.nodeCount
                    ? s.d_isOpenFaceNode.data() : nullptr,
                s.d_node_to_dof.data(),
                d_nodeOwnership.data(),
                dt, invRho, bodyForce, s.nodeCount, s.numOwnedDofs);
        }
        cudaDeviceSynchronize();
    };

    // --div-correct: sum(mdot) per node, computed ONCE (it depends only on the
    // velocity field, not on the advected component) and reused by all three.
    // Skew is excluded -- it already carries -1/2 q(div u) by construction.
    const bool divCorrectOn = s.useDivCorrect && !s.implicitAdvection
                              && s.advScheme != AdvScheme::Skew;
    if (divCorrectOn)
    {
        if (s.d_divU.size() != s.nodeCount) s.d_divU.resize(s.nodeCount);
        thrust::fill(thrust::device_pointer_cast(s.d_divU.data()),
                     thrust::device_pointer_cast(s.d_divU.data() + s.nodeCount),
                     RealType(0));
        if (eBlocks > 0)
        {
            accumulateFaceFluxDivergenceKernel<KeyType, RealType, ElementTag><<<eBlocks, s.blockSize>>>(
                c0, c1, c2, c3, c4, c5, c6, c7,
                advFieldU.data(), advFieldV.data(), advFieldW.data(),
                s.d_areaVec_x.data(), s.d_areaVec_y.data(), s.d_areaVec_z.data(),
                s.d_divU.data(), startElem, numLocal);
            cudaDeviceSynchronize();
        }
        // owner-complete, same fold the advection scatter uses
        s.domain.reverseExchangeNodeHaloAdd(s.d_divU);
        maybePeriodicSum<KeyType, RealType, ElementTag>(s, s.d_divU);
    }

    runPredictor(s.d_u, s.d_u_nm1, s.d_uStar, s.d_advU_n, s.d_advU_nm1, s.d_gradPx, s.d_uTarget, s.bodyForceX,
                 s.d_gradUx, s.d_gradUy, s.d_gradUz, advFieldU);
    runPredictor(s.d_v, s.d_v_nm1, s.d_vStar, s.d_advV_n, s.d_advV_nm1, s.d_gradPy, s.d_vTarget, s.bodyForceY,
                 s.d_gradVx, s.d_gradVy, s.d_gradVz, advFieldV);
    runPredictor(s.d_w, s.d_w_nm1, s.d_wStar, s.d_advW_n, s.d_advW_nm1, s.d_gradPz, s.d_wTarget, s.bodyForceZ,
                 s.d_gradWx, s.d_gradWy, s.d_gradWz, advFieldW);

    // FIX-B #3: project q* onto the open-face normal (zero tangential) BEFORE the
    // q* ghost publish, so the implicit-diffusion RHS and the pressure solve see a
    // normal-only open-face velocity. Gated on pumpDp>0 + both area-vec fields
    // owner-complete; no flag -> byte-identical.
    if (s.useOpenFaceNormalProj
        && s.d_isOpenFaceNode.size()  == s.nodeCount
        && s.d_inletAreaVecX.size()   == s.nodeCount
        && s.d_outletAreaVecX.size()  == s.nodeCount)
    {
        projectOpenFaceNormalKernel<RealType><<<nodeBlocks, s.blockSize>>>(
            s.d_uStar.data(), s.d_vStar.data(), s.d_wStar.data(),
            s.d_inletAreaVecX.data(), s.d_inletAreaVecY.data(), s.d_inletAreaVecZ.data(),
            s.d_outletAreaVecX.data(), s.d_outletAreaVecY.data(), s.d_outletAreaVecZ.data(),
            s.d_isOpenFaceNode.data(), s.nodeCount);
        cudaDeviceSynchronize();
    }

    // Sync ghosts of q* so the implicit RHS / CG warm-start read correct ghosts.
    s.domain.exchangeNodeHalo(s.d_uStar);
    s.domain.exchangeNodeHalo(s.d_vStar);
    s.domain.exchangeNodeHalo(s.d_wStar);

    // Periodic: broadcast master->slave so u* is identical on both sides of
    // the periodic boundary. Without this, the implicit diffusion RHS sees
    // a non-periodic u* and produces a non-periodic u**, propagating drift.
    if (s.bcKind == NSStepper<KeyType, RealType, ElementTag>::BCKind::Periodic && s.periodicMap)
    {
        int blk = 256, grd = int((s.nodeCount + blk - 1) / blk);
        const int* dp = s.periodicMap->d_periodicPartner.data();
        size_t nN     = s.nodeCount;
        mars::fem::periodicBroadcastKernel<<<grd, blk>>>(dp, nN, s.d_uStar.data());
        mars::fem::periodicBroadcastKernel<<<grd, blk>>>(dp, nN, s.d_vStar.data());
        mars::fem::periodicBroadcastKernel<<<grd, blk>>>(dp, nN, s.d_wStar.data());
        cudaDeviceSynchronize();
        s.domain.exchangeNodeHalo(s.d_uStar);
        s.domain.exchangeNodeHalo(s.d_vStar);
        s.domain.exchangeNodeHalo(s.d_wStar);
    }
}

// -------------------------------------------------------------------------
// Step 2: IMPLICIT DIFFUSION. (M/dt + nu K) q** = (M/dt) q*  for each
// component. The matrix is FROZEN (assembled once at setup); per step we
// rebuild only the RHS. Velocity Dirichlet lift-off is applied to the RHS
// for each component using its own qTarget array.
// -------------------------------------------------------------------------
template<typename KeyType, typename RealType, typename ElementTag = HexTag>
void runImplicitDiffusionStep(NSStepper<KeyType, RealType, ElementTag>& s, RealType dt)
{
    const auto& d_nodeOwnership = s.ownershipMap();
    const int nodeBlocks  = (s.nodeCount + s.blockSize - 1) / s.blockSize;

    // dt-consistency: the diffusion matrices baked M/dt_matrix (BDF1) and
    // 3M/(2 dt_matrix) (BDF2) at setup. With adaptive CFL dt changes per step;
    // if the matrix keeps the stale dt, the solve gives u** ~ (dt_matrix/dt)*u*
    // -> at tiny nu (negligible K) this MULTIPLIES velocity every shrinking-dt
    // step and the run blows up. Patch the mass diagonal by the delta so the
    // matrix coefficient matches the current dt (the RHS already uses it).
    // Skip Dirichlet rows: BC enforcement set their diagonal to 1 (not mass/dt),
    // so the delta-patch must touch interior rows only. Needs d_isBdryDof sized
    // to the owned DOFs; if absent (shouldn't happen for Pump) skip the patch.
    if (dt != s.matrixDt && s.matrixDt > RealType(0)
        && s.d_isBdryDof.size() == static_cast<size_t>(s.numOwnedDofs)) {
        const int dofBlocks = (s.numOwnedDofs + s.blockSize - 1) / s.blockSize;
        const RealType dInv1 = RealType(1) / dt - RealType(1) / s.matrixDt;       // BDF1: M/dt
        addLumpedMassDiagonalInteriorKernel<RealType><<<dofBlocks, s.blockSize>>>(
            s.d_mass.data(), s.d_diagPtr.data(), s.d_isBdryDof.data(), dInv1,
            s.d_valuesVel.data(), s.numOwnedDofs);
        if (s.useBdf2 && s.d_valuesVel_bdf2.size() > 0) {
            const RealType dInv2 = RealType(3) / (RealType(2) * dt)
                                 - RealType(3) / (RealType(2) * s.matrixDt);      // BDF2: 3M/(2dt)
            addLumpedMassDiagonalInteriorKernel<RealType><<<dofBlocks, s.blockSize>>>(
                s.d_mass.data(), s.d_diagPtr.data(), s.d_isBdryDof.data(), dInv2,
                s.d_valuesVel_bdf2.data(), s.numOwnedDofs);
        }
        cudaDeviceSynchronize();
        s.matrixDt = dt;
    }

    // BDF1 (step 0): mass coefficient = 1/dt, matrix = Avel.
    // BDF2 (step >= 1): mass coefficient = 3/(2*dt), matrix = Avel_bdf2.
    const bool bdf2Active = (s.useBdf2 && s.bdfStep >= 1 && s.d_valuesVel_bdf2.size() > 0);
    const RealType invDt  = bdf2Active ? (RealType(3) / (RealType(2) * dt))
                                       : (RealType(1) / dt);

    // Semi-implicit advection: rebuild the velocity operator as
    //   (mass coef)*M + nu*K + C(u^n)
    // before this step's three solves. The pristine base is restored first,
    // because C changes every step and would otherwise pile up. u^n
    // (d_u/d_v/d_w) is still ghost-complete from the predictor's exchange,
    // which the element-mean advecting velocity needs. Only the matrix that is
    // ACTIVE this step is rebuilt; the other one is rebuilt when it becomes
    // active, and nothing else in the step reads either.
    if constexpr (std::is_same_v<ElementTag, TetTag> || std::is_same_v<ElementTag, HexTag>)
    {
        if (s.implicitAdvection
            && s.d_isBdryDof.size() == static_cast<size_t>(s.numOwnedDofs))
        {
            RealType* velVals = bdf2Active ? s.Avel_bdf2.valuesPtr() : s.Avel.valuesPtr();
            const auto& base  = bdf2Active ? s.d_velBaseBdf2 : s.d_velBase;
            if (base.size() != static_cast<size_t>(s.nnz))
            {
                if (s.rank == 0)
                    std::cerr << "ERROR: --implicit-advection velocity-matrix base missing\n";
                MPI_Abort(MPI_COMM_WORLD, 1);
            }
            thrust::copy(thrust::device,
                         thrust::device_pointer_cast(base.data()),
                         thrust::device_pointer_cast(base.data() + s.nnz),
                         thrust::device_pointer_cast(velVals));

            // Re-bake the mass coefficient for the CURRENT dt: the restore put
            // back the coefficient for velBaseDt and adaptive CFL moves dt.
            // Interior rows only -- Dirichlet rows carry diag=1, not mass/dt.
            if (dt != s.velBaseDt && s.velBaseDt > RealType(0))
            {
                const RealType cNew = bdf2Active ? RealType(3) / (RealType(2) * dt)
                                                 : RealType(1) / dt;
                const RealType cOld = bdf2Active ? RealType(3) / (RealType(2) * s.velBaseDt)
                                                 : RealType(1) / s.velBaseDt;
                const int dofBlocks = (s.numOwnedDofs + s.blockSize - 1) / s.blockSize;
                addLumpedMassDiagonalInteriorKernel<RealType><<<dofBlocks, s.blockSize>>>(
                    s.d_mass.data(), s.d_diagPtr.data(), s.d_isBdryDof.data(),
                    cNew - cOld, velVals, s.numOwnedDofs);
            }

            if (s.elementCount > 0 && s.useFaceFlux && s.faceFluxConvection)
            {
                // Upwind on the stored flux F^n (mars_face_flux.hpp), all local elements, owned rows;
                // the outlets' boundary faces on the diagonal.
                const auto c = faceFluxConn(s);
                int eB       = int((s.elementCount + s.blockSize - 1) / s.blockSize);
                faceFluxConvectionKernel<KeyType, RealType, ElementTag><<<eB, s.blockSize>>>(
                    c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7], s.d_faceFlux.data(), s.faceFluxUpwindEps,
                    s.d_node_to_dof.data(), s.d_isBdryDof.data(), s.d_rowPtr.data(), s.d_colInd.data(), velVals,
                    s.numOwnedDofs, s.elementCount);
                faceFluxEnsureOutlets(s);
                if (s.nodeCount > 0 && s.d_outletAreaVecX.size() == s.nodeCount)
                    faceFluxOutletConvectionKernel<RealType><<<int((s.nodeCount + s.blockSize - 1) / s.blockSize), s.blockSize>>>(
                        s.d_faceFluxOutlet.data(), s.d_u.data(), s.d_v.data(), s.d_w.data(), s.d_outletAreaVecX.data(),
                        s.d_outletAreaVecY.data(), s.d_outletAreaVecZ.data(), s.d_node_to_dof.data(), s.d_isBdryDof.data(),
                        s.d_diagPtr.data(), velVals, s.numOwnedDofs, s.nodeCount, s.faceFluxBackflowBeta,
                        s.d_faceFluxBackflowBetaNode.empty() ? nullptr : s.d_faceFluxBackflowBetaNode.data());
            }
            else if (s.elementCount > 0)
            {
                // All local elements (owned + halo), owned rows only -- the same
                // pattern the PSPG stiffness scatter uses. No reverse fold is
                // needed: an owned row's full element ring is present locally.
                const auto& d_conn = s.domain.getElementToNodeConnectivity();
                auto cp = connPtrs<ElementTag, KeyType>(d_conn);
                int eB = int((s.elementCount + s.blockSize - 1) / s.blockSize);
                if constexpr (std::is_same_v<ElementTag, HexTag>)
                    assembleConvectionHexKernel<KeyType, RealType><<<eB, s.blockSize>>>(
                        cp[0], cp[1], cp[2], cp[3], cp[4], cp[5], cp[6], cp[7],
                        s.domain.getNodeX().data(), s.domain.getNodeY().data(),
                        s.domain.getNodeZ().data(),
                        s.d_u.data(), s.d_v.data(), s.d_w.data(),
                        s.d_node_to_dof.data(), d_nodeOwnership.data(), s.d_isBdryDof.data(),
                        s.d_rowPtr.data(), s.d_colInd.data(), s.numOwnedDofs,
                        s.nuCached, dt, s.useSupg ? 1 : 0,
                        velVals, s.elementCount);
                else
                    assembleConvectionTetKernel<KeyType, RealType><<<eB, s.blockSize>>>(
                        cp[0], cp[1], cp[2], cp[3],
                        s.domain.getNodeX().data(), s.domain.getNodeY().data(),
                        s.domain.getNodeZ().data(),
                        s.d_u.data(), s.d_v.data(), s.d_w.data(),
                        s.d_node_to_dof.data(), d_nodeOwnership.data(), s.d_isBdryDof.data(),
                        s.d_rowPtr.data(), s.d_colInd.data(), s.numOwnedDofs,
                        s.nuCached, dt, s.useSupg ? 1 : 0,
                        velVals, s.elementCount);
            }
            cudaDeviceSynchronize();
        }
    }
    else if (s.implicitAdvection && s.rank == 0 && s.bdfStep == 0)
    {
        std::cerr << "WARNING: --implicit-advection is implemented for tets and hexes only; ignored\n";
    }

    cstone::DeviceVector<RealType> b(s.numOwnedDofs);
    cstone::DeviceVector<RealType> xVec(s.numTotalDofs);

    // Face-flux convection, second order: per component the deferred correction's net outflow per
    // control volume, from u^n and G u^n (lagged; mars_face_flux.hpp), subtracted from the RHS.
    cstone::DeviceVector<RealType> hoSrc[3];
    const bool faceFluxHO = s.useFaceFlux && s.faceFluxConvection && s.faceFluxSecondOrder && s.implicitAdvection;
    if (faceFluxHO)
    {
        const cstone::DeviceVector<RealType>* comp[3] = {&s.d_u, &s.d_v, &s.d_w};
        const auto c          = faceFluxConn(s);
        const size_t numLocal = s.domain.localElementCount();
        cstone::DeviceVector<RealType> gx, gy, gz;
        for (int k = 0; k < 3; ++k)
        {
            faceFluxNodalGradient<KeyType, RealType, ElementTag>(s, comp[k]->data(), gx, gy, gz);
            faceFluxZero(hoSrc[k], s.nodeCount);
            if (numLocal > 0)
            {
                faceFluxDeferredCorrectionKernel<KeyType, RealType, ElementTag><<<int((numLocal + s.blockSize - 1) / s.blockSize), s.blockSize>>>(
                    c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7], s.domain.getNodeX().data(), s.domain.getNodeY().data(),
                    s.domain.getNodeZ().data(), s.d_faceFlux.data(), s.faceFluxUpwindEps, comp[k]->data(), gx.data(),
                    gy.data(), gz.data(), s.faceFluxLimiter, s.faceFluxVenkatC, hoSrc[k].data(), s.domain.startIndex(),
                    numLocal);
                cudaDeviceSynchronize();
            }
            s.domain.reverseExchangeNodeHaloAdd(hoSrc[k]);
        }
    }

    auto runImplicit = [&] (cstone::DeviceVector<RealType>& qStar,
                             cstone::DeviceVector<RealType>& qStarStar,
                             cstone::DeviceVector<RealType>& qTarget,
                             const cstone::DeviceVector<RealType>& qLift,
                             const cstone::DeviceVector<RealType>& qHO,
                             int axis) -> int
    {
        // RHS = (mass coef) * mass * qStar; coef = 1/dt for BDF1, 3/(2dt) for BDF2.
        thrust::fill(thrust::device_pointer_cast(b.data()),
                     thrust::device_pointer_cast(b.data() + s.numOwnedDofs),
                     RealType(0));
        buildVelocityImplicitRhsKernel<RealType><<<nodeBlocks, s.blockSize>>>(
            qStar.data(), s.d_node_to_dof.data(), d_nodeOwnership.data(),
            s.d_mass.data(), invDt, b.data(), s.nodeCount, s.numOwnedDofs);
        cudaDeviceSynchronize();

        // FIX 2: subtract the Dirichlet lift on interior rows (b -= K[row,bdry]*qTarget),
        // captured once at setup. Dirichlet rows carry lift=0 and are overwritten by
        // enforceBcRhsFromTargetKernel below, so order is safe.
        if (s.useDirichletLift && qLift.size() == static_cast<size_t>(s.numOwnedDofs))
        {
            auto bp = thrust::device_pointer_cast(b.data());
            thrust::transform(thrust::device, bp, bp + s.numOwnedDofs,
                              thrust::device_pointer_cast(qLift.data()), bp,
                              thrust::minus<RealType>());
            cudaDeviceSynchronize();
        }
        // Face-flux convection's deferred correction (owned rows; Dirichlet rows are overwritten below).
        if (qHO.size() == s.nodeCount && s.nodeCount > 0)
        {
            const int* n2d    = s.d_node_to_dof.data();
            const uint8_t* own = d_nodeOwnership.data();
            const RealType* h = qHO.data();
            RealType* bb      = b.data();
            const int nOwned  = s.numOwnedDofs;
            thrust::for_each(thrust::device, thrust::counting_iterator<size_t>(0), thrust::counting_iterator<size_t>(s.nodeCount),
                             [n2d, own, h, bb, nOwned] __device__ (size_t i) {
                                 const int d = n2d[i];
                                 if (own[i] == 1 && d >= 0 && d < nOwned) bb[d] -= h[i];
                             });
            cudaDeviceSynchronize();
        }

        enforceBcRhsFromTargetKernel<RealType><<<nodeBlocks, s.blockSize>>>(
            s.d_isBdryDof.data(), qTarget.data(),
            s.d_node_to_dof.data(), d_nodeOwnership.data(),
            b.data(), s.nodeCount, s.numOwnedDofs);
        cudaDeviceSynchronize();

        // Warm-start x with qStar scattered into DOF order.
        cudaMemset(xVec.data(), 0, s.numTotalDofs * sizeof(RealType));
        thrust::for_each(thrust::device,
                          thrust::counting_iterator<size_t>(0),
                          thrust::counting_iterator<size_t>(s.nodeCount),
                          [nodeToDof = s.d_node_to_dof.data(),
                           src       = qStar.data(),
                           xOut      = xVec.data()] __device__(size_t i) {
                              int dof = nodeToDof[i];
                              if (dof >= 0) xOut[dof] = src[i];
                          });
        cudaDeviceSynchronize();

        // Path B: cross-rank slave rows are now Dirichlet-identity. Zero
        // b[slave] AND x_warm[slave] so the initial residual r[slave] = 0
        // throughout CG (the Ap[slave] = 1*p[slave] term plus the
        // periodicBroadcastDofKernel skip-mask keep p[slave]=0 every iter,
        // so r[slave] stays 0). Without this, r[slave] = -nu*Kdiag*qStar
        // would freeze a non-zero floor that prevents ||r||/||b|| from ever
        // hitting tolerance. Post-solve crossRankPeriodicBroadcastDof in
        // solveOneComponent restores x[slave] := x[master_owned_D].
        if (s.numRanks > 1
            && s.bcKind == NSStepper<KeyType, RealType, ElementTag>::BCKind::Periodic
            && s.periodicMap != nullptr
            && !s.periodicMap->cross_.d_sendOwnedSlaveIds_.empty())
        {
            int nSend = int(s.periodicMap->cross_.d_sendOwnedSlaveIds_.size());
            int blk = (nSend + s.blockSize - 1) / s.blockSize;
            zeroDofAtCrossRankSlavesKernel<RealType><<<blk, s.blockSize>>>(
                s.periodicMap->cross_.d_sendOwnedSlaveIds_.data(),
                s.d_node_to_dof.data(),
                nSend, s.numOwnedDofs, b.data());
            // xVec is sized numTotalDofs but the slave dofs are in [0, numOwnedDofs)
            zeroDofAtCrossRankSlavesKernel<RealType><<<blk, s.blockSize>>>(
                s.periodicMap->cross_.d_sendOwnedSlaveIds_.data(),
                s.d_node_to_dof.data(),
                nSend, s.numOwnedDofs, xVec.data());
            cudaDeviceSynchronize();
        }

        // Velocity matrix is mass-dominated -> force the in-house CG even under
        // --solver=hypre (Hypre/AMG is reserved for the DDT pressure operator).
        // EXCEPT with --implicit-advection: C(u^n) makes the matrix
        // non-symmetric and CG is then invalid (not merely slow), so that path
        // goes to Hypre GMRES. Preconditioner still comes from
        // MARS_HYPRE_PRECOND; jacobi is the sane default for a mass-dominated
        // operator, BoomerAMG is not.
        const bool nonSym = s.implicitAdvection
                            && (std::is_same_v<ElementTag, TetTag> || std::is_same_v<ElementTag, HexTag>);
        // Free-slip walls: this component is 0 at the slip nodes of its axis. Their rows (and columns,
        // which keeps a symmetric matrix symmetric for CG; the value is 0, so no lift) become identity
        // rows of a copy of the step's matrix, and their RHS 0.
        auto& Astep = bdf2Active ? s.Avel_bdf2 : s.Avel;
        const bool slip = s.slipActive[axis];
        if (slip)
        {
            const int dofBlocks = (s.numOwnedDofs + s.blockSize - 1) / s.blockSize;
            if (s.nnz > 0)
                cudaCheckCall(cudaMemcpy(s.AvelSlip.valuesPtr(), Astep.valuesPtr(), size_t(s.nnz) * sizeof(RealType),
                                         cudaMemcpyDeviceToDevice));
            if (s.numOwnedDofs > 0)
            {
                enforceBcMatrixKernel<RealType><<<dofBlocks, s.blockSize>>>(
                    s.d_isSlipDof[axis].data(), s.d_rowPtr.data(), s.d_colInd.data(), s.d_diagPtr.data(),
                    s.AvelSlip.valuesPtr(), s.numOwnedDofs);
                enforceBcColMatrixKernelByNode<RealType><<<dofBlocks, s.blockSize>>>(
                    s.d_isSlipNode[axis].data(), s.d_node_to_dof.data(), s.d_dofToNode.data(), s.numTotalDofs,
                    s.d_rowPtr.data(), s.d_colInd.data(), s.AvelSlip.valuesPtr(), s.numOwnedDofs);
                const uint8_t* m = s.d_isSlipDof[axis].data();
                RealType* bb     = b.data();
                RealType* xx     = xVec.data();
                thrust::for_each(thrust::device, thrust::counting_iterator<int>(0), thrust::counting_iterator<int>(s.numOwnedDofs),
                                 [m, bb, xx] __device__ (int d) {
                                     if (m[d]) bb[d] = xx[d] = RealType(0);
                                 });
            }
            cudaCheckError();
            cudaCheckCall(cudaDeviceSynchronize());
        }
        return solveOneComponent<KeyType, RealType, ElementTag>(
            s, b, xVec, qStarStar,
            slip ? s.AvelSlip : Astep,
            nonSym ? KrylovHint::GMRES : KrylovHint::PCG,
            /*forceCG=*/!nonSym, /*unscaleInvSqrt=*/nullptr,
            /*precondMat=*/nullptr, /*forceGmres=*/nonSym);
    };

    s.lastUIters = runImplicit(s.d_uStar, s.d_uStarStar, s.d_uTarget, s.d_velLiftU, hoSrc[0], 0);
    s.lastVIters = runImplicit(s.d_vStar, s.d_vStarStar, s.d_vTarget, s.d_velLiftV, hoSrc[1], 1);
    s.lastWIters = runImplicit(s.d_wStar, s.d_wStarStar, s.d_wTarget, s.d_velLiftW, hoSrc[2], 2);

    // Sync ghosts of q** for the divergence scatter (face donors read q** at
    // ghost corners on rank boundaries).
    s.domain.exchangeNodeHalo(s.d_uStarStar);
    s.domain.exchangeNodeHalo(s.d_vStarStar);
    s.domain.exchangeNodeHalo(s.d_wStarStar);

    // Periodic: broadcast master->slave so u** is identical on both sides.
    // The divergence scatter reads u** at face corners; an asymmetric u**
    // produces an asymmetric div(u**) source, which biases the pressure
    // solve and feeds the runaway. See mars_periodic_bc.hpp + post-corrector
    // broadcast for the matching pattern at u^{n+1}.
    if (s.bcKind == NSStepper<KeyType, RealType, ElementTag>::BCKind::Periodic && s.periodicMap)
    {
        int blk = 256, grd = int((s.nodeCount + blk - 1) / blk);
        const int* dp = s.periodicMap->d_periodicPartner.data();
        size_t nN     = s.nodeCount;
        mars::fem::periodicBroadcastKernel<<<grd, blk>>>(dp, nN, s.d_uStarStar.data());
        mars::fem::periodicBroadcastKernel<<<grd, blk>>>(dp, nN, s.d_vStarStar.data());
        mars::fem::periodicBroadcastKernel<<<grd, blk>>>(dp, nN, s.d_wStarStar.data());
        cudaDeviceSynchronize();
        s.domain.exchangeNodeHalo(s.d_uStarStar);
        s.domain.exchangeNodeHalo(s.d_vStarStar);
        s.domain.exchangeNodeHalo(s.d_wStarStar);
    }
}

// Is the weak divergence's opening SURFACE term active?
//
//   D_i(u) = -int grad(N_i).u dV  +  oint N_i (u.n) dA
//
// The volume term is computeFemDivergenceTetKernel; this predicate decides
// whether the second half is added. Three conditions, each for a reason:
//
//  - FEM weak divergence only (useFemProjection + tet). The P1 face quadrature is
//    the boundary term belonging to the test function N_i. The SCS/CVFEM
//    divergence tests against the control-volume indicator instead, whose
//    boundary term is the lumped u_i.areaVec_i -- a different formula. Mixing the
//    two families is what amplifies divergence, so the SCS path is left alone.
//  - --opening-flux-source not set. That flag selects the older external patch,
//    which computes the same integral from the PRESCRIBED opening velocity. It
//    stays available as the A/B against this term and for the cases that need a
//    prescribed rather than a measured flux; the two never both fire.
//  - the FEM Gram operator is not the one being solved (nnzFemGram == 0, i.e. no
//    MARS_FEMGRAM_SOLVE). That path solves the exact conjugate A = D M^-1 D^T,
//    assembled from the VOLUME term alone. Giving D boundary rows here without
//    giving D^T the matching ones would break the pairing that makes it exact --
//    and adding them to D^T would change the pressure BC implied at the opening
//    (the homogeneous Neumann on phi comes from omitting the surface term). That
//    path is opt-in and unused, so it keeps its old behaviour untouched.
//
// Every term comes from a CLI flag, so the answer is the SAME on every rank --
// deliberately, so a collective can sit next to the call. Whether this rank has
// any facets to scatter is a separate, per-rank question, handled inside
// addFemOpeningSurfaceTerm.
template<typename KeyType, typename RealType, typename ElementTag>
bool femOpeningSurfaceActive(const NSStepper<KeyType, RealType, ElementTag>& s)
{
    return s.useFemProjection
        && std::is_same_v<ElementTag, TetTag>
        && !s.useOpeningFluxSource
        && s.nnzFemGram == 0;
}

// Scatter oint N_i (u.n) dA over this rank's owned opening facets into divAccNode.
// Call it on the same velocity the volume term used, and BEFORE the caller's
// reverseExchangeNodeHaloAdd so ghost corners fold to their owners.
template<typename KeyType, typename RealType, typename ElementTag>
void addFemOpeningSurfaceTerm(NSStepper<KeyType, RealType, ElementTag>& s,
                              const RealType* vx, const RealType* vy, const RealType* vz,
                              cstone::DeviceVector<RealType>& divAccNode)
{
    const size_t numFacets = s.d_openingTriAreaX.size();
    if (numFacets == 0) return;
    const int fBlocks = int((numFacets + s.blockSize - 1) / s.blockSize);
    addFemOpeningSurfaceDivergenceKernel<RealType><<<fBlocks, s.blockSize>>>(
        s.d_openingTriNode.data(),
        s.d_openingTriAreaX.data(), s.d_openingTriAreaY.data(), s.d_openingTriAreaZ.data(),
        vx, vy, vz,
        divAccNode.data(), numFacets);
    cudaDeviceSynchronize();
}

// Is the SCS/CVFEM control-volume opening boundary term active?
//
// The CVFEM divergence closes a boundary node's clipped dual cell with
// u_i . areaVec_i (addScsOpeningBoundaryDivergenceKernel). Conditions:
//
//  - SCS divergence family (NOT useFemProjection). The Galerkin path has its own
//    boundary term, femOpeningSurfaceActive above; exactly one of the two fires.
//  - --opening-flux-source not set. Same rule as on the FEM path: that flag
//    selects the prescribed-velocity patch and this term steps aside, so the two
//    are an A/B and can never both fire.
//  - the solved pressure operator is not built from D. On the DDT branch the
//    ASSEMBLED/Hypre route actually solves K (s.Apre) -- see
//    "auto& pressureMat = useDDTop ? s.AddT : s.Apre" further down -- so only its
//    RHS is affected, which is the same insulation the FEM path has. The
//    matrix-free route and MARS_HYPRE_USE_DDT both apply the Gram form
//    D M^-1 D^T, where a D carrying boundary rows and a D^T without them stop
//    being adjoints; those keep their old behaviour untouched.
//
// nnzDDT is read per rank, but the useAssembledCG branch below already depends on
// it the same way, so this is no weaker an assumption than the existing code.
template<typename KeyType, typename RealType, typename ElementTag>
bool scsOpeningBoundaryActive(const NSStepper<KeyType, RealType, ElementTag>& s)
{
    // Assembled DDT; or the face-flux projection on K (divT gradient, validateFaceFlux), whose RHS is
    // built from the same divAccNode and which would otherwise miss the inlet's flux. The eligible
    // outlets are skipped inside (their flux is the face flux's).
    const bool operatorTakesIt = (s.pressureSolve == PressureSolveKind::DDT && s.nnzDDT > 0) ||
                                 (s.useFaceFlux && s.pressureSolve == PressureSolveKind::K);
    return !s.useFemProjection
        && !s.useOpeningFluxSource
        && operatorTakesIt
        && s.solverKind == SolverKind::Hypre
        && std::getenv("MARS_HYPRE_USE_DDT") == nullptr;
}

// Add u_i . areaVec_i at the opening nodes. Call AFTER reverseExchangeNodeHaloAdd
// (see the kernel comment for why this one is owned-only-after, not scatter-before).
template<typename KeyType, typename RealType, typename ElementTag>
void addScsOpeningBoundaryTerm(NSStepper<KeyType, RealType, ElementTag>& s,
                               const RealType* vx, const RealType* vy, const RealType* vz,
                               const uint8_t* ownership,
                               cstone::DeviceVector<RealType>& divAccNode)
{
    if (s.d_inletAreaVecX.size() != s.nodeCount || s.d_outletAreaVecX.size() != s.nodeCount)
        return;
    const int nodeBlocks = int((s.nodeCount + s.blockSize - 1) / s.blockSize);
    addScsOpeningBoundaryDivergenceKernel<RealType><<<nodeBlocks, s.blockSize>>>(
        vx, vy, vz,
        s.d_inletAreaVecX.data(),  s.d_inletAreaVecY.data(),  s.d_inletAreaVecZ.data(),
        s.d_outletAreaVecX.data(), s.d_outletAreaVecY.data(), s.d_outletAreaVecZ.data(),
        ownership, divAccNode.data(), s.nodeCount,
        s.useFaceFlux && s.d_faceFluxOutlet.size() == s.nodeCount ? s.d_faceFluxOutlet.data() : nullptr);
    cudaCheckError();
    cudaCheckCall(cudaDeviceSynchronize());
}

// -------------------------------------------------------------------------
// Step 3: PRESSURE POISSON. K phi = (rho/dt) div(u**). The un-normalized
// divAccNode is exactly the integrated source f_i*V_i, so the lumped RHS is
// rhs[dof] = (rho/dt) * divAccNode[node(dof)] -- no separate
// normalize-then-multiply-by-V chain. Enforce the pin (single Dirichlet DOF
// at the chosen corner) on the RHS each step.
//
// Can be called in isolation with a pre-populated (s.d_uStarStar,
// s.d_vStarStar, s.d_wStarStar) and ghosts in sync. Useful for reproducing
// the DDT bug without the surrounding momentum solve.
// -------------------------------------------------------------------------
// uIter/vIter/wIter: velocity iterate for the FEM weak divergence. nullptr
// (default) reads u** -- the normal single-correction call. The PISO inner
// loop in runCorrectorStep (--correctors=N) passes the just-corrected u so
// passes 2..N rebuild the residual divergence of the CURRENT iterate. Only
// the FEM-projection branch consults these; the SCS/VMS/RC builds always read
// u** (the PISO loop is gated on useFemProjection, so they never get an
// override).
template<typename KeyType, typename RealType, typename ElementTag = HexTag>
void runPressureSolveStep(NSStepper<KeyType, RealType, ElementTag>& s, RealType dt, RealType rho,
                          const RealType* uIter = nullptr,
                          const RealType* vIter = nullptr,
                          const RealType* wIter = nullptr)
{
    const auto& d_nodeOwnership = s.ownershipMap();
    const auto& d_conn          = s.domain.getElementToNodeConnectivity();
    // connPtrs gives NodesPerElem pointers; c4..c7 stay nullptr for tet (the
    // templated Phase-1 kernels read c0..c3 only when ElementTag==TetTag).
    auto cp = connPtrs<ElementTag, KeyType>(d_conn);
    const KeyType* c0 = cp[0]; const KeyType* c1 = cp[1];
    const KeyType* c2 = cp[2]; const KeyType* c3 = cp[3];
    const KeyType* c4 = nullptr; const KeyType* c5 = nullptr;
    const KeyType* c6 = nullptr; const KeyType* c7 = nullptr;
    if constexpr (std::is_same_v<ElementTag, HexTag>) { c4 = cp[4]; c5 = cp[5]; c6 = cp[6]; c7 = cp[7]; }
    // OWNED-only per-element scatter (proven-green pattern, commit 5da5d6a).
    // Looping owned+halo here would DOUBLE-COUNT shared rank-boundary faces
    // because the halo element on this rank is the same physical element the
    // owning rank already scatters; reverseExchangeNodeHaloAdd then folds the
    // ghost-side contribution back to owner, giving 2x at shared faces and 4x
    // at shared corners.
    const size_t startElem = s.domain.startIndex();
    const size_t numLocal  = s.domain.localElementCount();
    const int nodeBlocks   = (s.nodeCount + s.blockSize - 1) / s.blockSize;
    const int eBlocks      = numLocal > 0 ? int((numLocal + s.blockSize - 1) / s.blockSize) : 0;
    // Pressure-RHS coefficient MUST be the reciprocal of the corrector's effective
    // dt for the projection to fully zero divergence: the corrector removes
    // (dtEff/rho)*D^T phi and A=D M^-1 D^T, so div(u^{n+1}) = div(u**)*(1 - dtEff*invDt).
    // Under BDF2 the corrector uses dtEff=2dt/3 (see below), so invDt MUST be 3/(2dt),
    // not 1/dt -- otherwise (1 - (2dt/3)/dt)=1/3 of the divergence survives EVERY
    // BDF2 step (masked at high viscosity, fatal at low nu). Mirror the corrector flag.
    const bool bdf2ActivePress = (s.useBdf2 && s.bdfStep >= 1 && s.d_valuesVel_bdf2.size() > 0);
    const RealType invDt   = bdf2ActivePress ? (RealType(3) / (RealType(2) * dt))
                                             : (RealType(1) / dt);

    cstone::DeviceVector<RealType> b(s.numOwnedDofs);
    cstone::DeviceVector<RealType> xVec(s.numTotalDofs);

    cstone::DeviceVector<RealType> d_divAccNode(s.nodeCount, RealType(0));
    // Face-flux projection: F* on every local element (halo included: the formula is element-local
    // on halo-complete nodal fields, so every rank gets the same values), from u** and, when its
    // scale is not 0, the Rhie-Chow bracket on p^n. The bracket's smooth term is the gradient the
    // predictor used (d_gradP*, which holds zeros on ghosts: copied and exchanged here), so it swaps
    // exactly what u** carries.
    if (s.useFaceFlux)
    {
        if (!s.penalisedProjection && !s.faceFluxOperatorBuilt)
            faceFluxPressureOperator<KeyType, RealType, ElementTag>(s, nullptr);
        if (!s.faceFluxChecked)
        {
            faceFluxSelfCheck<KeyType, RealType, ElementTag>(s);
            s.faceFluxChecked = true;
        }
        cstone::DeviceVector<RealType> gpx, gpy, gpz;
        if (s.faceFluxRcScale != RealType(0))
        {
            gpx = s.d_gradPx;
            gpy = s.d_gradPy;
            gpz = s.d_gradPz;
            s.domain.exchangeNodeHalo(gpx);
            s.domain.exchangeNodeHalo(gpy);
            s.domain.exchangeNodeHalo(gpz);
        }
        if (s.elementCount > 0)
        {
            faceFluxPredictKernel<KeyType, RealType, ElementTag><<<int((s.elementCount + s.blockSize - 1) / s.blockSize), s.blockSize>>>(
                c0, c1, c2, c3, c4, c5, c6, c7, s.domain.getNodeX().data(), s.domain.getNodeY().data(),
                s.domain.getNodeZ().data(), uIter ? uIter : s.d_uStarStar.data(), vIter ? vIter : s.d_vStarStar.data(),
                wIter ? wIter : s.d_wStarStar.data(), s.d_p.data(), gpx.data(), gpy.data(), gpz.data(),
                s.penalisedProjection ? s.d_penaltyBeta.data() : nullptr, s.d_areaVec_x.data(),
                s.d_areaVec_y.data(), s.d_areaVec_z.data(), s.faceFluxRcScale / (invDt * rho), s.faceFluxRcBetaPower,
                s.faceFluxRcSmoothMode, s.d_isBdryNode.size() == s.nodeCount ? s.d_isBdryNode.data() : nullptr,
                s.d_isSlipNode[0].size() == s.nodeCount ? s.d_isSlipNode[0].data() : nullptr,
                s.d_isSlipNode[1].size() == s.nodeCount ? s.d_isSlipNode[1].data() : nullptr,
                s.d_isSlipNode[2].size() == s.nodeCount ? s.d_isSlipNode[2].data() : nullptr, s.d_faceFlux.data(),
                s.elementCount);
            cudaDeviceSynchronize();
        }
    }
    if (eBlocks > 0 && s.useFaceFlux)
    {
        faceFluxScatterKernel<KeyType, ElementTag, RealType><<<eBlocks, s.blockSize>>>(
            c0, c1, c2, c3, c4, c5, c6, c7, s.d_faceFlux.data(), d_divAccNode.data(), startElem, numLocal);
        cudaDeviceSynchronize();
    }
    else if (eBlocks > 0)
    {
        // Rhie-Chow corrected divergence: adds the compact pressure-velocity
        // coupling term that suppresses the checkerboard pressure mode on
        // Q1-Q1 co-located grids. Standard CVFEM/co-located-FV stabilization
        // (Nalu-Wind, OpenFOAM). Element-generic via scsLR<ElementTag> +
        // ElemTraits<ElementTag>::ScsPerElem. tau auto = dt/rho.
        bool useRC = s.useRhieChow;
        // VMS path is opt-in AND tet-only (the kernel uses Tet4CVFEM::jacobian_and_dNdx).
        bool useVMS = s.useVMSStab && std::is_same_v<ElementTag, TetTag>;
        // Two pressure stabilizations at once cannot be attributed: PSPG adds tau*L (units L^2) to
        // the operator, VMS adds an explicit lagged pressure-gradient difference (units T/rho) to
        // the RHS, tuned independently. Warn once rather than silently measure their sum.
        if (useVMS && s.usePSPG && s.rank == 0)
        {
            static bool warned = false;
            if (!warned)
            {
                std::cout << "  WARNING: --vms-stab and --pspg are BOTH on. Two pressure "
                             "stabilizations with different physical dimensions; results cannot be "
                             "attributed to either. Drop one for an A/B.\n";
                warned = true;
            }
        }
        // FEM-consistent weak divergence (tet-only, --pressure-k). Takes
        // precedence over the VMS/RC SCS variants: the projection contracts
        // only when divergence and corrector gradient are the SAME weak-form
        // pair; mixing a stabilized SCS divergence with the FEM corrector
        // would reintroduce the inconsistency this path removes.
        bool useFemDiv = s.useFemProjection && std::is_same_v<ElementTag, TetTag>;
        if (useFemDiv)
        {
            // Volume term b_i = -integral(grad N_i . u**). The matching opening
            // surface integral oint N_i (u**.n) dA is scattered right after this
            // block by addFemOpeningSurfaceTerm -- part of the operator, not a
            // source added from outside. Walls contribute 0 (u=0). Reverse-halo +
            // periodic folding after this block is identical to the SCS path.
            computeFemDivergenceTetKernel<KeyType, RealType><<<eBlocks, s.blockSize>>>(
                c0, c1, c2, c3,
                uIter ? uIter : s.d_uStarStar.data(),
                vIter ? vIter : s.d_vStarStar.data(),
                wIter ? wIter : s.d_wStarStar.data(),
                s.domain.getNodeX().data(), s.domain.getNodeY().data(), s.domain.getNodeZ().data(),
                d_divAccNode.data(), startElem, numLocal);
        }
        else if (useVMS)
        {
            // Nalu-Wind VMS pressure stabilization: tau*(G(p) - dp/dx_ip).A, no A.dx.
            //
            // G(p) is the PREDICTOR'S gradient, copied and halo-completed below -- NOT a fresh
            // Green-Gauss one. It has to be the same discrete operator or the Rhie-Chow swap
            // cannot cancel. (This comment previously described the old fresh-gradient design and
            // contradicted the code 40 lines below it.)
            // normalize by lumped mass -> +grad p, halo-complete. This is exactly
            // Nalu's G_i(p). dp/dx_ip (the element ip gradient) is +grad p too, so
            // the residual (G - dp/dx) is sign-consistent.
            // tau has to be the coefficient the CORRECTOR actually applies, or the swap does not
            // cancel: the corrector uses dtEff = 2*dt/3 under BDF2 (see :9810), so a plain dt/rho
            // here is 1.5x off whenever BDF2 is active. OpenAccel's fractional-step branch uses
            // D = dt/(gamma1*rho) for the same reason (navierStokesAssembler.cpp:191).
            // Build the ONE frozen context for this step and use it here. Everything downstream --
            // diagnostics and the acceptance residual -- reads s.vmsCtx rather than reconstructing
            // its own, so "same coefficients, gradient, timestep and BDF state" is a property
            // rather than a claim. A rebuild after the corrector would see a different p.
            buildVmsFluxCtx<KeyType, RealType, ElementTag>(s, dt, rho, s.vmsCtx);
            const bool     bdf2Vms = s.vmsCtx.bdf2;
            const RealType tauV    = s.vmsCtx.tauScalar;
            const auto& d_x = s.domain.getNodeX();
            const auto& d_y = s.domain.getNodeY();
            const auto& d_z = s.domain.getNodeZ();

            // --- fresh projected nodal gradient of p (+grad p), halo-complete ---
            // G(p) is the PREDICTOR'S OWN gradient, copied then halo-completed -- now inside
            // buildVmsFluxCtx (s.vmsCtx.Gx/Gy/Gz). Kept here because the reasoning is load-bearing:
            //
            // It must be the same discrete operator the predictor injected, or the smooth halves
            // of the Rhie-Chow swap never cancel: the predictor uses M^-1 D^T p, and a fresh
            // Green-Gauss SCS gradient is a different operator, so (M^-1 D^T - G)p is left over as
            // uncontrolled explicit pressure feedback.
            //
            // But it CANNOT be read directly: normalizeGradientPerNodeKernel ZEROES every
            // non-owned node, and nothing exchanges afterwards, so ghosts hold 0 -- not a
            // sign-flipped value, as an earlier version of this comment wrongly claimed. Reading it
            // raw gives G_f = 0.5*(G_owned + 0) on halo faces: a bounded 50% under-estimate, not an
            // unbounded error. (The 1e+147 blowup had other causes -- see the tau/rho note below.)
            // Copying and exchanging gives each ghost its owner's value.

            // keepSmooth=false by default (compact -dpdx only): the full Nalu
            // G-dpdx form double-counts grad p on the Chorin post-predictor u**
            // and ramps |p| unbounded (validated on cube16). Set
            // MARS_VMS_COMPACT_ONLY=1 to A/B the compact form.
            // FULL difference form by default (2026-09-04). Dropping the smooth half was
            // justified by "SIMPLE/PISO's u* = HbyA does not yet contain grad p" -- but OpenAccel's
            // predictor DOES carry it as a source (navierStokesAssemblerNodeTerms.cpp:128-130), and
            // so does ours (see the BDF1 comment at :2452). Both are incremental, so the structures
            // match and the term should never have been split.
            //
            // Rhie-Chow is a SWAP, not an addition: -D*(grad p - Gp) removes the interpolated nodal
            // gradient the momentum equation injected into u and installs the compact element
            // gradient in its place. The smooth parts cancel BY CONSTRUCTION, leaving a 4th-order
            // term. Keeping only -dp/dx leaves an uncancelled explicit -tau*lap(p^n) on the Poisson
            // RHS -- bigger p, bigger correction, bigger p, which is the doubling-every-step
            // runaway measured on 2026-09-04.
            bool keepSmooth = (std::getenv("MARS_VMS_COMPACT_ONLY") == nullptr);
            // Sized on first use; the blend needs the PREVIOUS step's flux, so it must persist.
            if (s.d_mDotPrev.size() != numLocal * ElemTraits<ElementTag>::ScsPerElem)
            {
                s.d_mDotPrev.resize(numLocal * ElemTraits<ElementTag>::ScsPerElem);
                thrust::fill(thrust::device, thrust::device_pointer_cast(s.d_mDotPrev.data()), thrust::device_pointer_cast(s.d_mDotPrev.data() + s.d_mDotPrev.size()), RealType(0));
            }
            // MARS_VMS_DIAG_TAU: replace the global tau with OpenAccel's V/a_P,
            // read off the ASSEMBLED momentum diagonal so the coefficient adapts
            // per node instead of being one number for the whole mesh.
            // D = alpha_u * V/a_P off the ASSEMBLED momentum diagonal is what OpenAccel actually
            // uses (navierStokesAssembler.cpp:191), and the URF is already folded in because their
            // postAssemble scales the diagonal by 1/urf BEFORE computing D (phiAssembler.h:1176).
            // Default ON now: a single global tau cannot be right everywhere, which is the same
            // reason K + tau*L is inert.
            // alpha_u * V/a_P off the ACTIVE momentum diagonal, halo-complete -- built once in
            // buildVmsFluxCtx, under the same MARS_VMS_GLOBAL_TAU opt-out.
            const RealType* tauNodePtr =
                (s.vmsCtx.tauNode.size() == s.nodeCount) ? s.vmsCtx.tauNode.data() : nullptr;
            computeDivergenceVMSTetKernel<KeyType, RealType><<<eBlocks, s.blockSize>>>(
                c0, c1, c2, c3,
                s.d_uStarStar.data(), s.d_vStarStar.data(), s.d_wStarStar.data(),
                s.d_p.data(),
                s.vmsCtx.Gx.data(), s.vmsCtx.Gy.data(), s.vmsCtx.Gz.data(),  // frozen, halo-complete
                d_x.data(), d_y.data(), d_z.data(),
                s.d_areaVec_x.data(), s.d_areaVec_y.data(), s.d_areaVec_z.data(),
                tauV, tauNodePtr, keepSmooth,
                s.relaxMass, thrust::raw_pointer_cast(s.d_mDotPrev.data()),
                (s.d_isBdryNode.size() == s.nodeCount ? s.d_isBdryNode.data() : nullptr),
                d_divAccNode.data(), startElem, numLocal);
            // s.vmsCtx now OUTLIVES this scope, so the old function-scope free hazard is gone;
            // the sync stays because the caller reads d_divAccNode straight after.
            cudaDeviceSynchronize();
        }
        else if (useRC)
        {
            RealType tauRC = s.rhieChowTau;
            if (tauRC <= 0) tauRC = dt / rho;
            const auto& d_x = s.domain.getNodeX();
            const auto& d_y = s.domain.getNodeY();
            const auto& d_z = s.domain.getNodeZ();
            computeDivergenceRhieChowKernel<KeyType, RealType, ElementTag><<<eBlocks, s.blockSize>>>(
                c0, c1, c2, c3, c4, c5, c6, c7,
                s.d_uStarStar.data(), s.d_vStarStar.data(), s.d_wStarStar.data(),
                s.d_p.data(),
                s.d_gradPx.data(), s.d_gradPy.data(), s.d_gradPz.data(),
                d_x.data(), d_y.data(), d_z.data(),
                s.d_areaVec_x.data(), s.d_areaVec_y.data(), s.d_areaVec_z.data(),
                tauRC,
                d_divAccNode.data(), startElem, numLocal);
        }
        else
        {
            computeDivergencePerNodeKernel<KeyType, RealType, ElementTag><<<eBlocks, s.blockSize>>>(
                c0, c1, c2, c3, c4, c5, c6, c7,
                s.d_uStarStar.data(), s.d_vStarStar.data(), s.d_wStarStar.data(),
                s.d_areaVec_x.data(), s.d_areaVec_y.data(), s.d_areaVec_z.data(),
                d_divAccNode.data(), startElem, numLocal);
        }
        cudaDeviceSynchronize();
    }
    // Second half of D: the opening surface integral, on the SAME velocity the
    // volume term just used. Runs outside the eBlocks guard because a rank can own
    // opening facets without owning elements. See femOpeningSurfaceActive above for
    // why it is limited to the FEM path.
    const bool openingSurface = femOpeningSurfaceActive<KeyType, RealType, ElementTag>(s);
    if (openingSurface)
    {
        addFemOpeningSurfaceTerm<KeyType, RealType, ElementTag>(
            s,
            uIter ? uIter : s.d_uStarStar.data(),
            vIter ? vIter : s.d_vStarStar.data(),
            wIter ? wIter : s.d_wStarStar.data(),
            d_divAccNode);
    }
    // MARS_OFS_DBG: the net OUTWARD flux through the openings as the operator sees
    // it -- the direct counterpart of the [ofs-dbg2] Qin_raw/Qout_raw line the
    // external source prints, so the two paths compare on one number. Per facet the
    // three corner contributions sum to tot/3, and each facet lives on exactly one
    // rank, so no ownership gate is needed. openingSurface is rank-uniform, so this
    // collective is safe; a rank with no facets contributes 0.
    if (openingSurface && std::getenv("MARS_OFS_DBG"))
    {
        const size_t numFacets = s.d_openingTriAreaX.size();
        const int* triNode  = s.d_openingTriNode.data();
        const RealType* aX  = s.d_openingTriAreaX.data();
        const RealType* aY  = s.d_openingTriAreaY.data();
        const RealType* aZ  = s.d_openingTriAreaZ.data();
        const RealType* vxP = uIter ? uIter : s.d_uStarStar.data();
        const RealType* vyP = vIter ? vIter : s.d_vStarStar.data();
        const RealType* vzP = wIter ? wIter : s.d_wStarStar.data();
        RealType loc = (numFacets == 0) ? RealType(0)
            : mars::transformReduce(thrust::counting_iterator<size_t>(0),
                thrust::counting_iterator<size_t>(numFacets),
                [triNode, aX, aY, aZ, vxP, vyP, vzP] __device__ (size_t f) -> RealType {
                    RealType t = 0;
                    for (int j = 0; j < 3; ++j)
                    {
                        int n = triNode[3 * f + j];
                        if (n >= 0) t += vxP[n] * aX[f] + vyP[n] * aY[f] + vzP[n] * aZ[f];
                    }
                    return t / RealType(3);
                },
                RealType(0), thrust::plus<RealType>());
        RealType net = 0;
        MPI_Allreduce(&loc, &net, 1,
                      std::is_same<RealType, double>::value ? MPI_DOUBLE : MPI_FLOAT,
                      MPI_SUM, MPI_COMM_WORLD);
        if (s.rank == 0)
            std::cout << "  [ofs-dbg2] [native-surface] net outward opening flux = "
                      << std::scientific << net << std::defaultfloat
                      << "  (inlet-only when the outlet rows are Dirichlet)\n";
    }
    s.domain.reverseExchangeNodeHaloAdd(d_divAccNode);
    maybePeriodicSum<KeyType, RealType, ElementTag>(s, d_divAccNode);
    // Face flux: the outlet control volumes' boundary faces, u** . A_b (owned, so after the fold).
    if (s.useFaceFlux)
    {
        faceFluxAddOutletFlux<KeyType, RealType, ElementTag>(s, uIter ? uIter : s.d_uStarStar.data(),
                                                             vIter ? vIter : s.d_vStarStar.data(),
                                                             wIter ? wIter : s.d_wStarStar.data(), d_divAccNode);
        // The target's change: phi_b = p_bar^{n+1} - p_bar^n in the outlet rows' closure is known, so its
        // part of the row moves to the right: the outflow it removes, (dtEff/rho) beta_i |A_b|^2 / V_i dp.
        faceFluxAddOutletTargetChange<KeyType, RealType, ElementTag>(s, RealType(1) / (invDt * rho), d_divAccNode);
    }
    // Face flux: what the other openings add below (the SCS term at the inlet and the ineligible outlet
    // nodes, or the prescribed source), kept for the final balance (runCorrectorStep): each opening
    // flux enters the RHS and the balance exactly once.
    cstone::DeviceVector<RealType> faceFluxBefore;
    if (s.useFaceFlux) faceFluxBefore = d_divAccNode;

    // Closing term for the CVFEM control volumes at the openings, on the SOLVED
    // velocity. divAccNode and the per-node area-vectors are both owner-complete
    // here, so an owned-only add is exact -- the same placement the prescribed
    // source below uses, for the same reason.
    //
    // NOTE what this does and does not reach under --outlet=do-nothing: the outlet
    // area-vector is nonzero only ON the outlet, every owned outlet DOF is
    // pressure-Dirichlet there, and the Dirichlet RHS enforce overwrites those
    // rows -- so the outlet half is discarded and cannot move phi. It is kept
    // because it is the operator's term, not a patch: it becomes load-bearing the
    // moment the outlet is not a full Dirichlet face (mass-conserving outlet,
    // single pin, --flux-neumann). What DOES reach the solve here is the inlet
    // half, and it differs from the prescribed source: u** carries the PER-NODE
    // inlet normal, while the prescribed source uses one global direction.
    const bool scsOpening = scsOpeningBoundaryActive<KeyType, RealType, ElementTag>(s);
    if (scsOpening)
    {
        addScsOpeningBoundaryTerm<KeyType, RealType, ElementTag>(
            s,
            uIter ? uIter : s.d_uStarStar.data(),
            vIter ? vIter : s.d_vStarStar.data(),
            wIter ? wIter : s.d_wStarStar.data(),
            d_nodeOwnership.data(), d_divAccNode);
    }
    // MARS_OFS_DBG: the DISCRETE opening fluxes this term injected, per side, so
    // they can be read against the prescribed [ofs-dbg2] numbers and against the
    // analytic Q_in = inletU*areaIn the [bc-sanity] ratio divides by.
    // sideFlux does an MPI_Allreduce, so EVERY term deciding whether to enter here
    // must be rank-uniform or a rank that skips deadlocks the rest. nnzDDT and the
    // area-vector sizes are per-rank -- a rank owning no opening node has neither --
    // so they are checked INSIDE sideFlux, which then contributes 0 instead of
    // skipping the collective. Only CLI flags and env vars gate the block.
    if (!s.useFemProjection && !s.useOpeningFluxSource
        && s.pressureSolve == PressureSolveKind::DDT
        && s.solverKind == SolverKind::Hypre
        && std::getenv("MARS_HYPRE_USE_DDT") == nullptr
        && std::getenv("MARS_OFS_DBG"))
    {
        auto sideFlux = [&] (const RealType* ax, const RealType* ay, const RealType* az,
                             bool haveSide) -> RealType {
            const RealType* vxP = uIter ? uIter : s.d_uStarStar.data();
            const RealType* vyP = vIter ? vIter : s.d_vStarStar.data();
            const RealType* vzP = wIter ? wIter : s.d_wStarStar.data();
            RealType loc = 0;
            if (haveSide)
                loc = mars::transformReduce(thrust::counting_iterator<size_t>(0),
                    thrust::counting_iterator<size_t>(s.nodeCount),
                    [own = d_nodeOwnership.data(), ax, ay, az, vxP, vyP, vzP] __device__ (size_t i) -> RealType {
                        return (own[i] == 1) ? (vxP[i]*ax[i] + vyP[i]*ay[i] + vzP[i]*az[i]) : RealType(0); },
                    RealType(0), thrust::plus<RealType>());
            RealType g = 0;
            MPI_Allreduce(&loc, &g, 1,
                          std::is_same<RealType, double>::value ? MPI_DOUBLE : MPI_FLOAT,
                          MPI_SUM, MPI_COMM_WORLD);
            return g;
        };
        const bool haveIn  = (s.d_inletAreaVecX.size()  == s.nodeCount);
        const bool haveOut = (s.d_outletAreaVecX.size() == s.nodeCount);
        RealType qInDisc  = sideFlux(s.d_inletAreaVecX.data(),  s.d_inletAreaVecY.data(),  s.d_inletAreaVecZ.data(),  haveIn);
        RealType qOutDisc = sideFlux(s.d_outletAreaVecX.data(), s.d_outletAreaVecY.data(), s.d_outletAreaVecZ.data(), haveOut);
        if (s.rank == 0)
            std::cout << "  [ofs-dbg2] [native-cv] discrete inlet flux=" << std::scientific << qInDisc
                      << " outlet flux=" << qOutDisc
                      << " net=" << (qInDisc + qOutDisc)
                      << std::defaultfloat
                      << "  (outlet half is discarded where its rows are Dirichlet)\n";
    }

    // FIX 1: add the inlet+outlet opening surface flux that the interior SCS
    // scatter cannot reach. divAccNode is now owner-complete; the per-node opening
    // area-vectors are owner-complete too (driver does reverse-halo-add then publish,
    // counted once per owned node), so restricting the add to owned nodes is exact
    // and rank-safe. Uses the PRESCRIBED opening velocity (single global direction),
    // NOT the solved u**: inlet = Uinf*globalInletDir, outlet = outletU*globalOutletDir.
    // The per-node area-vectors sum to the global aIn/aOut, so the inlet term sums to
    // -Q_in and the outlet term to +Q_out=+Q_in (mass-conserving), cancelling EXACTLY
    // at step0 -- the single-pin Neumann pressure system stays compatible (no FIX-1
    // one-sided blowup). REQUIRES the mass-conserving outlet (outletU>0); a do-nothing
    // outlet leaves outletU<=0 -> outlet term ~0 -> imbalance. Off unless
    // --opening-flux-source.
    if (s.useOpeningFluxSource
        && s.d_inletAreaVecX.size() == s.nodeCount
        && s.d_outletAreaVecX.size() == s.nodeCount)
    {
        // MARS_OFS_DBG: print the source magnitude + divAccNode max before/after +
        // the global net source, so we SEE if it is a giant localized spike or
        // imbalanced. Gated on env, free in production.
        // sumOwned below does an MPI_Allreduce, so what gates CALLING it must be
        // rank-uniform -- ofsDbgOn. Folding "rank == 0" into that flag made rank 0
        // enter the collective alone and hang every other rank (seen 2026-09-03 on
        // 4 ranks). ofsDbg gates only the PRINTING.
        const bool ofsDbgOn = (std::getenv("MARS_OFS_DBG") != nullptr);
        const bool ofsDbg   = ofsDbgOn && (s.rank == 0);
        auto maxAbsOwned = [&] (const RealType* p) -> RealType {
            const auto& d_own = s.domain.getNodeOwnershipMap();
            return mars::transformReduce(thrust::counting_iterator<size_t>(0), thrust::counting_iterator<size_t>(s.nodeCount),
                [own = d_own.data(), p] __device__ (size_t i) -> RealType {
                    return (own[i] == 1) ? fabs(p[i]) : RealType(0); },
                RealType(0), thrust::maximum<RealType>());
        };
        auto sumOwned = [&] (const RealType* p) -> RealType {
            const auto& d_own = s.domain.getNodeOwnershipMap();
            RealType loc = mars::transformReduce(thrust::counting_iterator<size_t>(0), thrust::counting_iterator<size_t>(s.nodeCount),
                [own = d_own.data(), p] __device__ (size_t i) -> RealType {
                    return (own[i] == 1) ? p[i] : RealType(0); },
                RealType(0), thrust::plus<RealType>());
            RealType g = 0; MPI_Allreduce(&loc, &g, 1, std::is_same<RealType,double>::value?MPI_DOUBLE:MPI_FLOAT, MPI_SUM, MPI_COMM_WORLD);
            return g;
        };
        RealType divMaxBefore = ofsDbg ? maxAbsOwned(d_divAccNode.data()) : RealType(0);
        RealType sumBefore    = ofsDbgOn ? sumOwned(d_divAccNode.data())  : RealType(0);
        // raw owned sums of (vel.areaVec) per opening -- the ACTUAL discrete flux each
        // side injects, to see if inlet or outlet is the one not firing.
        auto fluxSum = [&] (RealType vx, RealType vy, RealType vz,
                            const RealType* ax, const RealType* ay, const RealType* az) -> RealType {
            const auto& d_own = s.domain.getNodeOwnershipMap();
            RealType loc = mars::transformReduce(thrust::counting_iterator<size_t>(0), thrust::counting_iterator<size_t>(s.nodeCount),
                [own = d_own.data(), ax, ay, az, vx, vy, vz] __device__ (size_t i) -> RealType {
                    return (own[i] == 1) ? (vx*ax[i] + vy*ay[i] + vz*az[i]) : RealType(0); },
                RealType(0), thrust::plus<RealType>());
            RealType g = 0; MPI_Allreduce(&loc, &g, 1, std::is_same<RealType,double>::value?MPI_DOUBLE:MPI_FLOAT, MPI_SUM, MPI_COMM_WORLD);
            return g;
        };
        // adjustPhi: the DISCRETE inlet and outlet fluxes differ (~1.5% here: the
        // per-node area-vectors sum to a slightly different value than the analytic
        // areaIn/areaOut the driver used to set outletU). That residual, x coef=rho/dt,
        // makes the single-pin Neumann RHS incompatible -> blowup. Measure both
        // discrete fluxes and RESCALE the outlet so it EXACTLY cancels the inlet.
        //
        // FEM-projection branch: the weak-form divergence needs the CONSISTENT
        // boundary integral oint(N_i u.n dA) per node, not the lumped u_i.areaVec_i.
        // The two agree in TOTAL but differ node-by-node (worst at the opening rim,
        // where the face spreads (A/12)(u_j+u_k).n onto each corner instead of
        // u_i.areaVec_i) -- under the FEM projection that fixed node-level mismatch
        // is a spurious mass source each step -> the geometric hot-spot blowup.
        // The driver pre-built the exact P1 weights at FULL strength; scale the
        // inlet by the live ramp (Uinf/uinfBase -- the lumped path gets the same
        // ramp by reading the live s.Uinf) and rescale the outlet by the same
        // oScale recipe so the net source is zero to machine precision.
        const bool femConsistent = s.useFemProjection
            && std::is_same_v<ElementTag, TetTag>
            && s.d_femFluxWin.size() == s.nodeCount
            && s.d_femFluxWout.size() == s.nodeCount;
        RealType Qin_raw, Qout_raw, oScale;
        if (femConsistent)
        {
            const RealType ramp = (s.uinfBase > RealType(0)) ? (s.Uinf / s.uinfBase)
                                                             : RealType(1);
            Qin_raw  = ramp * sumOwned(s.d_femFluxWin.data());
            Qout_raw = sumOwned(s.d_femFluxWout.data());
            // FIX-B #1: with two Dirichlet faces (pumpDp>0) the through-flow is
            // FREE -- use the RAW per-face flux (oScale=1) as the boundary mass
            // balance, NOT the net-zero rescale (which would re-impose the mass
            // constraint the head sets). Net-zero stays for the mass-conserving
            // prescribed-outlet path.
            // Pressure outlet (--outlet=do-nothing): the outlet rows are Dirichlet p=0,
            // so their RHS is discarded and the (free, unknown) outlet flux must NOT be
            // supplied. There is also no sum(b)=0 condition to satisfy -- the Dirichlet
            // face anchors the system -- so no net-zero rescale. Inlet term only.
            oScale   = s.outletDoNothing      ? RealType(0)
                     : s.useFluxPressureBc    ? RealType(1)
                     : ((std::fabs(Qout_raw) > RealType(0)) ? (-Qin_raw / Qout_raw) : RealType(0));
            addConsistentOpeningFluxKernel<RealType><<<nodeBlocks, s.blockSize>>>(
                ramp, oScale,
                s.d_femFluxWin.data(), s.d_femFluxWout.data(),
                d_nodeOwnership.data(), d_divAccNode.data(), s.nodeCount);
        }
        else
        {
            Qin_raw  = fluxSum(s.Uinf*s.inletDirX, s.Uinf*s.inletDirY, s.Uinf*s.inletDirZ,
                               s.d_inletAreaVecX.data(), s.d_inletAreaVecY.data(), s.d_inletAreaVecZ.data());
            Qout_raw = fluxSum(s.outletU*s.outletDirX, s.outletU*s.outletDirY, s.outletU*s.outletDirZ,
                               s.d_outletAreaVecX.data(), s.d_outletAreaVecY.data(), s.d_outletAreaVecZ.data());
            // Same reasoning as the consistent branch above: a pressure outlet needs no
            // outlet term and no net-zero rescale.
            oScale   = s.outletDoNothing ? RealType(0)
                     : ((std::fabs(Qout_raw) > RealType(0)) ? (-Qin_raw / Qout_raw) : RealType(0));
            addOpeningFluxSourceKernel<RealType><<<nodeBlocks, s.blockSize>>>(
                RealType(s.Uinf * s.inletDirX), RealType(s.Uinf * s.inletDirY), RealType(s.Uinf * s.inletDirZ),
                s.d_inletAreaVecX.data(), s.d_inletAreaVecY.data(), s.d_inletAreaVecZ.data(),
                d_nodeOwnership.data(), d_divAccNode.data(), s.nodeCount);
            addOpeningFluxSourceKernel<RealType><<<nodeBlocks, s.blockSize>>>(
                RealType(oScale * s.outletU * s.outletDirX), RealType(oScale * s.outletU * s.outletDirY), RealType(oScale * s.outletU * s.outletDirZ),
                s.d_outletAreaVecX.data(), s.d_outletAreaVecY.data(), s.d_outletAreaVecZ.data(),
                d_nodeOwnership.data(), d_divAccNode.data(), s.nodeCount);
        }
        cudaDeviceSynchronize();
        // Collective: every rank must call it, only rank 0 prints the result.
        RealType sumAfter = ofsDbgOn ? sumOwned(d_divAccNode.data()) : RealType(0);
        if (ofsDbg) {
            std::cout << "  [ofs-dbg2] " << (femConsistent ? "[consistent-P1] " : "[lumped] ")
                      << "Qin_raw=" << std::scientific << Qin_raw
                      << " Qout_raw=" << Qout_raw << " oScale=" << oScale
                      << " rescaled-outlet=" << (oScale*Qout_raw)
                      << " net=" << (Qin_raw + oScale*Qout_raw) << " (should be ~0)"
                      << std::defaultfloat << "\n";
            RealType divMaxAfter = maxAbsOwned(d_divAccNode.data());
            std::cout << "  [ofs-dbg] divAccNode |max| before=" << std::scientific << divMaxBefore
                      << " after=" << divMaxAfter
                      << "  | sum(divAcc) before=" << sumBefore << " after=" << sumAfter
                      << " (net source=" << (sumAfter - sumBefore) << ")"
                      << "  Uinf=" << s.Uinf << " outletU=" << s.outletU
                      << " inletDir=(" << s.inletDirX << "," << s.inletDirY << "," << s.inletDirZ << ")"
                      << " coef=rho/dt" << std::defaultfloat << "\n";
        }
    }
    if (s.useFaceFlux)
    {
        s.d_faceFluxOpeningSource.resize(s.nodeCount);
        if (s.nodeCount > 0)
            thrust::transform(thrust::device, thrust::device_pointer_cast(d_divAccNode.data()),
                              thrust::device_pointer_cast(d_divAccNode.data() + s.nodeCount),
                              thrust::device_pointer_cast(faceFluxBefore.data()),
                              thrust::device_pointer_cast(s.d_faceFluxOpeningSource.data()), thrust::minus<RealType>());
    }

    // Source-of-NaN trace: count non-finite divAccNode over ALL owned nodes and
    // over the owned-BOUNDARY subset separately. The interior diagnostic below
    // (maxOwnedInteriorAbs) excludes boundary DOFs, so a boundary NaN is
    // invisible to it -- this catches it. Gated behind env, free in production.
    if (std::getenv("MARS_DDT_RHS_TRACE"))
    {
        const uint8_t* ownPtr = s.domain.getNodeOwnershipMap().data();
        const int*     dofPtr = s.d_node_to_dof.data();
        const uint8_t* bndPtr = s.d_isBdryDof.data();
        const RealType* dP    = d_divAccNode.data();
        size_t nN = s.nodeCount;
        long long locBadAll = mars::transformReduce(thrust::counting_iterator<size_t>(0), thrust::counting_iterator<size_t>(nN),
            [ownPtr, dofPtr, dP] __device__ (size_t i) -> long long {
                if (ownPtr[i] != 1 || dofPtr[i] < 0) return 0LL;
                return isfinite(static_cast<double>(dP[i])) ? 0LL : 1LL;
            }, 0LL, thrust::plus<long long>());
        long long locBadBnd = mars::transformReduce(thrust::counting_iterator<size_t>(0), thrust::counting_iterator<size_t>(nN),
            [ownPtr, dofPtr, bndPtr, dP] __device__ (size_t i) -> long long {
                if (ownPtr[i] != 1) return 0LL;
                int dof = dofPtr[i];
                if (dof < 0 || !bndPtr[dof]) return 0LL;
                return isfinite(static_cast<double>(dP[i])) ? 0LL : 1LL;
            }, 0LL, thrust::plus<long long>());
        long long gBadAll = 0, gBadBnd = 0;
        MPI_Allreduce(&locBadAll, &gBadAll, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
        MPI_Allreduce(&locBadBnd, &gBadBnd, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
        if (s.rank == 0)
            std::cout << "  [DDT-rhs] post-divexch divAccNode owned: nonfinite(all)="
                      << gBadAll << " nonfinite(boundary)=" << gBadBnd << "\n";
    }

    // Diagnostic: |div(u**)| max BEFORE the corrector. This is the source term
    // the pressure solve must cancel. Compare with lastDivMax (post-corrector)
    // to see how much the projection actually reduces divergence.
    //
    // Also stash the normalized per-node divergence into s.d_divUStar so the
    // rotational pressure correction in runCorrectorStep can read it without
    // recomputing the scatter. When rotational correction is off the field is
    // simply unused.
    {
        if (s.d_divUStar.size() != s.nodeCount) s.d_divUStar.resize(s.nodeCount);
        thrust::fill(thrust::device_pointer_cast(s.d_divUStar.data()),
                     thrust::device_pointer_cast(s.d_divUStar.data() + s.nodeCount),
                     RealType(0));
        normalizeDivergencePerNodeKernel<RealType><<<nodeBlocks, s.blockSize>>>(
            d_divAccNode.data(), s.d_massNode.data(),
            s.d_node_to_dof.data(), d_nodeOwnership.data(),
            s.d_divUStar.data(), s.nodeCount);
        cudaDeviceSynchronize();
        s.lastDivMaxPre = maxOwnedInteriorAbs<KeyType, RealType, ElementTag>(s, s.d_divUStar);
    }

    if (s.pressureSolve == PressureSolveKind::K)
    {
        // K-path: Galerkin Laplacian (K is for -Δu=f, so RHS = -coef * divAcc).
        thrust::fill(thrust::device_pointer_cast(b.data()),
                     thrust::device_pointer_cast(b.data() + s.numOwnedDofs), RealType(0));
        RealType coef = rho * invDt;
        buildPressureRhsKernel<RealType><<<nodeBlocks, s.blockSize>>>(
            d_divAccNode.data(), s.d_node_to_dof.data(),
            d_nodeOwnership.data(), coef, b.data(), s.nodeCount, s.numOwnedDofs);
        cudaDeviceSynchronize();
        // Pressure BC RHS: cavity zeroes the single pin DOF; channel zeroes
        // every owned Dirichlet-pressure DOF on the outflow face.
        if (s.pressurePinDof >= 0)
        {
            enforcePinRhsKernel<RealType><<<1, 1>>>(s.pressurePinDof, b.data());
            cudaDeviceSynchronize();
        }
        if (s.d_isPressureBdryDof.size() > 0 && !s.useFaceFlux)
        {
            int dofBlocks = (s.numOwnedDofs + s.blockSize - 1) / s.blockSize;
            // FIX B clamps p^{n+1} to the head (rhs=target-p^n); the rhs=0 path
            // would instead freeze p, killing the inlet->outlet gradient.
            if ((s.pumpDp > RealType(0) || s.outletPressureLift)
                && s.d_pPhiTargetDof.size() == (size_t)s.numOwnedDofs)
                enforcePressureBcRhsLiftKernel<RealType><<<dofBlocks, s.blockSize>>>(
                    s.d_isPressureBdryDof.data(), s.d_pPhiTargetDof.data(), s.d_p.data(),
                    s.d_dofToNode.data(), b.data(), s.numOwnedDofs);
            else
                enforcePressureBcRhsKernel<RealType><<<dofBlocks, s.blockSize>>>(
                    s.d_isPressureBdryDof.data(), b.data(), s.numOwnedDofs);
            cudaDeviceSynchronize();
        }
        // Periodic: project the RHS onto range(K) by subtracting its global
        // mean. The pure-Neumann Laplacian K has a constant-mode null space,
        // so K phi = b is solvable only when sum(b) = 0. Without this, CG hits
        // pAp <= 0 on the null-space direction and bails.
        if (s.bcKind == NSStepper<KeyType, RealType, ElementTag>::BCKind::Periodic && s.numOwnedDofs > 0)
        {
            auto bp = thrust::device_pointer_cast(b.data());
            RealType localSum = mars::reduce(bp, bp + s.numOwnedDofs,
                                                RealType(0), thrust::plus<RealType>());
            RealType globalSum = 0;
            long long localN = s.numOwnedDofs, globalN = 0;
            MPI_Datatype mpiR = std::is_same<RealType, double>::value ? MPI_DOUBLE : MPI_FLOAT;
            MPI_Allreduce(&localSum, &globalSum, 1, mpiR,        MPI_SUM, MPI_COMM_WORLD);
            MPI_Allreduce(&localN,   &globalN,   1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
            if (globalN > 0)
            {
                RealType mean = globalSum / RealType(globalN);
                thrust::transform(thrust::device, bp, bp + s.numOwnedDofs, bp,
                                  [mean] __device__ (RealType v) { return v - mean; });
            }
        }
        // Fresh warm-start: phi is per-step correction, not cumulative.
        cudaMemset(xVec.data(), 0, s.numTotalDofs * sizeof(RealType));
        // FEM projection: by default solve the AMG-friendly Galerkin K (Apre) and
        // correct with the FEM weak gradient (the K-path corrector, gated on
        // useFemProjection alone). K is an M-matrix Laplacian BoomerAMG coarsens
        // well and is spectrally equivalent to A_fem, so K-solve + FEM-gradient
        // contracts divergence to a small bounded residual (PSPG/PISO absorb it).
        // Solve the EXACT conjugate A_fem = D_fem M^-1 D_fem^T (machine-exact
        // div=0) ONLY when explicitly opted in (MARS_FEMGRAM_SOLVE built it, so
        // nnzFemGram>0); that operator is AMG-hostile and only converges on the
        // small mesh. RHS (b = -(rho/dt) D_fem u** + opening-flux source) is the
        // same for both. Tet-only.
        const bool useFemGramSolve = s.useFemProjection
                                     && std::is_same_v<ElementTag, TetTag>
                                     && s.nnzFemGram > 0;
        // K is SPD + M-matrix -> Hypre PCG+BoomerAMG is the right solver (fast,
        // GMRES for BOTH Hypre pressure paths. Hypre PCG+BoomerAMG false-
        // converges on the pinned pure-Neumann pressure operator (Gram OR
        // K+tau*L): the AMG V-cycle maps the first residual into the near-
        // constant null mode, so ||r||/||b|| drops below tol in ~2-3 iters
        // (cg_p=3) while phi is large-but-wrong and does NOT project -> div
        // never contracts. GMRES has the MinIter=3 floor that forces it past
        // that deceptive first cycle (cg_p jumps to tens) AND the null/best-
        // effort guard the PCG branch lacks. The pinned-Neumann operator gives
        // PCG no real advantage here anyway. Only the hint matters when
        // solverKind==Hypre; the in-house CG path ignores it.
        KrylovHint kHintK =
            (s.solverKind == SolverKind::Hypre)
              ? KrylovHint::GMRES
              : KrylovHint::PCG;
        auto& pressureMat = useFemGramSolve ? s.AFemGram : s.Apre;
        // Schur-complement preconditioning: solve the SCALED Gram operator A_hat
        // = D^-1/2 A_fem D^-1/2 but build the AMG V-cycle on the IDENTICALLY-
        // scaled Galerkin K (s.ApreScaled = D^-1/2 K D^-1/2, an M-matrix AMG
        // coarsens well). A_fem itself is AMG-hostile -- solving K-direct does
        // NOT project (proven: GMRES converges yet div blows up), and AMG-on-
        // A_fem stalls; raw A_fem is near-singular and GMRES stalls regardless.
        // Scaling fixes the eigenvalue; scaled-K keeps the preconditioner
        // consistent with the scaled operator. Opt out with
        // MARS_FEMGRAM_KPRECOND=0 (-> AMG-on-A_fem itself).
        bool useKPrecond = useFemGramSolve && s.ApreScaled.nnz() > 0;
        if (const char* ev = std::getenv("MARS_FEMGRAM_KPRECOND"))
            useKPrecond = useKPrecond && (std::string(ev) != "0");
        typename NSStepper<KeyType, RealType, ElementTag>::Matrix* precondMat =
            useKPrecond ? &s.ApreScaled : nullptr;
        // Symmetric-Jacobi scaling: s.AFemGram is the SCALED operator A_hat
        // (built at setup). Solve A_hat y = b_hat by scaling b -> b_hat = D^-1/2 b
        // here; solveOneComponent un-scales the result x = D^-1/2 y in place
        // (passed invSqrt below). The pin RHS is 0, which scales to 0, so the
        // pin stays consistent. Skipped when MARS_FEMGRAM_NOSCALE left the
        // invSqrt array empty (raw A_fem path).
        const RealType* femGramInvSqrt =
            (useFemGramSolve
             && s.d_femGramInvSqrtDiag.size() == size_t(s.numOwnedDofs))
            ? s.d_femGramInvSqrtDiag.data() : nullptr;
        if (femGramInvSqrt != nullptr && s.numOwnedDofs > 0)
        {
            int sb = (s.numOwnedDofs + s.blockSize - 1) / s.blockSize;
            applyInvSqrtScaleKernel<RealType><<<sb, s.blockSize>>>(
                femGramInvSqrt, b.data(), s.numOwnedDofs);
            cudaDeviceSynchronize();
        }
        s.lastPressureIters = solveOneComponent<KeyType, RealType, ElementTag>(
            s, b, xVec, s.d_phi, pressureMat, kHintK, /*forceCG=*/false,
            femGramInvSqrt, precondMat);
    }
    else  // DDT: (D M^{-1} D^T) phi = -(rho/dt) D u**
    {
        // DDT pressure: matrix-free Jacobi-CG is the DEFAULT (the else branch
        // below) -- unchanged, kept so we can return to it. The ASSEMBLED path
        // (s.AddT, built at setup) is opt-in via --solver=hypre: it solves the
        // SAME operator with Hypre FlexGMRES + BoomerAMG (or Jacobi). This was
        // previously dead because the bare Gram-form D M^-1 D^T has positive
        // boundary off-diagonals that BoomerAMG rejects -- now we assemble the
        // PSPG tau*L into the CSR too, which regularizes the operator toward
        // diagonal dominance so AMG (and even diagonal Jacobi under GMRES) can
        // precondition it. GMRES/FlexGMRES (not PCG) is mandatory: the operator
        // is SPSD with a constant null mode that PCG rejects (error 1).
        //
        // Two activations:
        //  - --solver=hypre  -> assembled FlexGMRES+AMG (the production target).
        //  - MARS_DDT_USE_ASSEMBLED_CG=1 with --solver=cg -> assembled CG, the
        //    bit-identity check vs the matrix-free apply (validates the assembler).
        const char* useAsmEv = std::getenv("MARS_DDT_USE_ASSEMBLED_CG");
        bool assembledDiagCG = (useAsmEv && std::string(useAsmEv) != "0")
                               && (s.solverKind == SolverKind::CG);
        bool useAssembledCG = (s.solverKind == SolverKind::Hypre && s.nnzDDT > 0)
                              || assembledDiagCG;
        if (useAssembledCG)
        {
            // DDT + (Hypre or assembled-CG): use the assembled DDT matrix
            // (s.AddT, built at setup). Build per-OWNED-DOF b exactly like the
            // K path does.
            thrust::fill(thrust::device_pointer_cast(b.data()),
                         thrust::device_pointer_cast(b.data() + s.numOwnedDofs),
                         RealType(0));
            RealType coef = rho * invDt;
            buildPressureRhsKernel<RealType><<<nodeBlocks, s.blockSize>>>(
                d_divAccNode.data(), s.d_node_to_dof.data(),
                d_nodeOwnership.data(), coef, b.data(), s.nodeCount, s.numOwnedDofs);
            cudaDeviceSynchronize();
            if (s.pressurePinDof >= 0)
            {
                enforcePinRhsKernel<RealType><<<1, 1>>>(s.pressurePinDof, b.data());
                cudaDeviceSynchronize();
            }
            if (s.d_isPressureBdryDof.size() > 0 && !s.useFaceFlux)
            {
                int dofBlocks = (s.numOwnedDofs + s.blockSize - 1) / s.blockSize;
                // FIX B lift (assembled-CG diagnostic path): clamp p^{n+1} to the
                // head so the assembled-CG A/B matches the matrix-free pump.
                if ((s.pumpDp > RealType(0) || s.outletPressureLift)
                    && s.d_pPhiTargetDof.size() == (size_t)s.numOwnedDofs)
                    enforcePressureBcRhsLiftKernel<RealType><<<dofBlocks, s.blockSize>>>(
                        s.d_isPressureBdryDof.data(), s.d_pPhiTargetDof.data(), s.d_p.data(),
                        s.d_dofToNode.data(), b.data(), s.numOwnedDofs);
                else
                    enforcePressureBcRhsKernel<RealType><<<dofBlocks, s.blockSize>>>(
                        s.d_isPressureBdryDof.data(), b.data(), s.numOwnedDofs);
                cudaDeviceSynchronize();
            }
            // RHS finiteness check. A non-finite entry here (e.g. a boundary
            // node whose divergence went bad upstream) would, if fed into the
            // SUM-Allreduce below, poison b on EVERY rank and make Hypre return
            // a generic error. The masked reduce localizes the source instead
            // of smearing NaN across the whole vector. Gated behind env so it
            // costs nothing in production.
            if (s.numOwnedDofs > 0 && std::getenv("MARS_DDT_RHS_TRACE"))
            {
                auto bp = thrust::device_pointer_cast(b.data());
                long long localBad = mars::transformReduce(bp, bp + s.numOwnedDofs,
                    [] __device__ (RealType v) -> long long {
                        return isfinite(static_cast<double>(v)) ? 0LL : 1LL;
                    }, 0LL, thrust::plus<long long>());
                RealType localMax = mars::transformReduce(bp, bp + s.numOwnedDofs,
                    [] __device__ (RealType v) -> RealType {
                        double d = static_cast<double>(v);
                        return isfinite(d) ? static_cast<RealType>(fabs(d)) : RealType(0);
                    }, RealType(0), thrust::maximum<RealType>());
                long long gBad = 0; RealType gMax = 0;
                MPI_Datatype mpiR = std::is_same<RealType, double>::value ? MPI_DOUBLE : MPI_FLOAT;
                MPI_Allreduce(&localBad, &gBad, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
                MPI_Allreduce(&localMax, &gMax, 1, mpiR, MPI_MAX, MPI_COMM_WORLD);
                if (s.rank == 0)
                    std::cout << "  [DDT-rhs] post-build owned-b: nonfinite=" << gBad
                              << " |b|max(finite)=" << gMax << "\n";
            }
            // Null-space projection: subtract mean(b)*1 so b lies in range(A).
            // Required ONLY for the pure-Neumann (periodic) operator, whose
            // constant null mode makes A phi = b solvable iff sum(b)=0. For
            // cavity (single Dirichlet pin) and channel/pump (Dirichlet outflow
            // face) the pin/face already removes the constant mode, so the K
            // path does NOT project there -- we match it exactly. Subtracting a
            // global mean from a pinned system is both unnecessary and, when an
            // upstream non-finite entry sneaks in, the mechanism that turned all
            // of b into NaN on every rank. The sum still uses a finiteness mask
            // as defense in depth.
            if (s.bcKind == NSStepper<KeyType, RealType, ElementTag>::BCKind::Periodic
                && s.numOwnedDofs > 0)
            {
                auto bp = thrust::device_pointer_cast(b.data());
                RealType localSum = mars::transformReduce(bp, bp + s.numOwnedDofs,
                    [] __device__ (RealType v) -> RealType {
                        double d = static_cast<double>(v);
                        return isfinite(d) ? static_cast<RealType>(d) : RealType(0);
                    }, RealType(0), thrust::plus<RealType>());
                RealType globalSum = 0;
                long long localN = s.numOwnedDofs, globalN = 0;
                MPI_Datatype mpiR = std::is_same<RealType, double>::value
                                    ? MPI_DOUBLE : MPI_FLOAT;
                MPI_Allreduce(&localSum, &globalSum, 1, mpiR, MPI_SUM, MPI_COMM_WORLD);
                MPI_Allreduce(&localN,   &globalN,   1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
                if (globalN > 0)
                {
                    RealType mean = globalSum / RealType(globalN);
                    thrust::transform(thrust::device, bp, bp + s.numOwnedDofs, bp,
                                      [mean] __device__ (RealType v) { return v - mean; });
                }
            }
            // Re-enforce the pin (RHS at pin must be 0).
            if (s.pressurePinDof >= 0)
            {
                enforcePinRhsKernel<RealType><<<1, 1>>>(s.pressurePinDof, b.data());
                cudaDeviceSynchronize();
            }
            cudaMemset(xVec.data(), 0, s.numTotalDofs * sizeof(RealType));
            // OPERATOR: use the GALERKIN LAPLACIAN K (s.Apre) by default, NOT the
            // Gram form D M^-1 D^T (s.AddT). Verified root cause of the 1e6-phi
            // blowup: the DDT diagonal is 0.25*|sum_g sigma_g A_g|^2 / V -- a square
            // of a CANCELLING signed sum of area-vectors, so it goes near-zero on
            // GOOD cells (not slivers; a real sliver gives a HUGE diagonal here),
            // creating near-zero eigenvalues -> A^-1 amplifies ~1e6. The Galerkin
            // K_ij = integral grad(N_i).grad(N_j) has diagonal ~h (sum of squares,
            // no cancellation) -> well-conditioned, AMG-friendly, no near-zero
            // eigenvalue. This is what the reference assembles; switching to it is
            // the structural fix. Nonzero Dirichlet identity rows make the full K system nonsymmetric.
            // MARS_HYPRE_USE_DDT=1 falls back to the DDT operator for comparison.
            bool useDDTop = (std::getenv("MARS_HYPRE_USE_DDT") != nullptr);
            auto& pressureMat = useDDTop ? s.AddT : s.Apre;
            // GMRES for BOTH operators. K (Apre) is SPD in principle, but PCG
            // breaks down (pAp<0, HYPRE error 256, ~3 iters) because BoomerAMG-as-
            // preconditioner is non-symmetric on GPU (GS-family relax) and the
            // pin row's diag=1 spike disturbs coarsening -> the effective
            // preconditioned operator isn't SPD for CG. GMRES tolerates that and
            // was the proven-converging path. The PCG debug override is disabled for prescribed outlets.
            s.lastPressureIters = solveOneComponent<KeyType, RealType, ElementTag>(
                s, b, xVec, s.d_phi, pressureMat, KrylovHint::GMRES);
            // DIAGNOSTIC: sample WHOLE vectors via D2H, compute max-abs on
            // host. Lets us see whether the solution actually propagated.
            // Active only when env MARS_DDT_DIAG_AFTER_HYPRE is set.
            if (std::getenv("MARS_DDT_DIAG_AFTER_HYPRE") && s.rank == 0
                && s.numOwnedDofs > 0)
            {
                std::vector<RealType> h_b(s.numOwnedDofs), h_x(s.numOwnedDofs);
                std::vector<RealType> h_phi(s.nodeCount);
                cudaMemcpy(h_b.data(),   b.data(),       s.numOwnedDofs * sizeof(RealType), cudaMemcpyDeviceToHost);
                cudaMemcpy(h_x.data(),   xVec.data(),    s.numOwnedDofs * sizeof(RealType), cudaMemcpyDeviceToHost);
                cudaMemcpy(h_phi.data(), s.d_phi.data(), s.nodeCount   * sizeof(RealType), cudaMemcpyDeviceToHost);
                RealType bMax = 0, xMax = 0, phiMax = 0;
                int bMaxIdx = -1, xMaxIdx = -1;
                for (int i = 0; i < s.numOwnedDofs; ++i) {
                    if (std::abs(h_b[i]) > bMax) { bMax = std::abs(h_b[i]); bMaxIdx = i; }
                    if (std::abs(h_x[i]) > xMax) { xMax = std::abs(h_x[i]); xMaxIdx = i; }
                }
                for (size_t i = 0; i < s.nodeCount; ++i)
                    if (std::abs(h_phi[i]) > phiMax) phiMax = std::abs(h_phi[i]);
                std::cout << "  [DDT-diag] |b|_max=" << bMax << " (at dof " << bMaxIdx << ")"
                          << "  |xVec|_max=" << xMax << " (at dof " << xMaxIdx << ")"
                          << "  |d_phi|_max=" << phiMax
                          << "  iters=" << s.lastPressureIters << "\n";
            }
        }
        else
        {
            cstone::DeviceVector<RealType> d_bNode(s.nodeCount, RealType(0));
            RealType coef = rho * invDt;
            buildPressureRhsDDTKernel<RealType><<<nodeBlocks, s.blockSize>>>(
                d_divAccNode.data(), s.d_node_to_dof.data(),
                d_nodeOwnership.data(), coef, d_bNode.data(), s.nodeCount);
            cudaDeviceSynchronize();
            // Periodic: D M^{-1} D^T is pure-Neumann with a constant null space.
            // Opening-flux pump: the single p=0 pin is a WEAK control of the DDT
            // constant null space; a boundary flux source excites that mode and the
            // Jacobi-PCG loses pAp>0 (residual grows -> garbage phi=1e7, the blowup).
            // Project the null-space component out of the RHS so the solve stays
            // well-behaved -- the same cure the periodic path uses.
            if (s.bcKind == NSStepper<KeyType, RealType, ElementTag>::BCKind::Periodic
                || s.useOpeningFluxSource)
            {
                mars::fem::removeMean<RealType>(s.domain, d_bNode, MPI_COMM_WORLD);
            }
            // MARS_OFS_DBG: is the RHS b huge at the OPENING nodes (tiny DDT diagonal
            // there) or uniform? print b|max overall vs b|max on inlet/outlet nodes.
            if (s.useOpeningFluxSource && std::getenv("MARS_OFS_DBG") && s.rank == 0) {
                const auto& d_own = s.domain.getNodeOwnershipMap();
                auto bMaxWhere = [&] (bool wantOpening) -> RealType {
                    const RealType* aIn = s.d_inletAreaVecX.data();
                    const RealType* aOut = s.d_outletAreaVecX.data();
                    return mars::transformReduce(thrust::counting_iterator<size_t>(0), thrust::counting_iterator<size_t>(s.nodeCount),
                        [own = d_own.data(), b = d_bNode.data(), n2d = s.d_node_to_dof.data(),
                         aIn, aOut, wantOpening] __device__ (size_t i) -> RealType {
                            if (own[i] != 1 || n2d[i] < 0) return RealType(0);
                            bool opening = (aIn[i]*aIn[i] > RealType(0)) || (aOut[i]*aOut[i] > RealType(0));
                            return (opening == wantOpening) ? fabs(b[i]) : RealType(0);
                        }, RealType(0), thrust::maximum<RealType>());
                };
                std::cout << "  [ofs-dbg3] b|max opening=" << std::scientific << bMaxWhere(true)
                          << " interior=" << bMaxWhere(false)
                          << " (diagDDT range printed above)"
                          << std::defaultfloat << "\n";
            }
            s.lastPressureIters = solvePressureDDT<KeyType, RealType, ElementTag>(s, d_bNode, s.d_phi);
            // MARS_OFS_DBG: WHERE is phi huge -- opening nodes (local, tiny diagonal)
            // or everywhere (global drift)? this distinguishes the last 2 hypotheses.
            if (s.useOpeningFluxSource && std::getenv("MARS_OFS_DBG") && s.rank == 0) {
                const auto& d_own = s.domain.getNodeOwnershipMap();
                auto phiMaxWhere = [&] (bool wantOpening) -> RealType {
                    const RealType* aIn = s.d_inletAreaVecX.data();
                    const RealType* aOut = s.d_outletAreaVecX.data();
                    return mars::transformReduce(thrust::counting_iterator<size_t>(0), thrust::counting_iterator<size_t>(s.nodeCount),
                        [own = d_own.data(), ph = s.d_phi.data(), aIn, aOut, wantOpening] __device__ (size_t i) -> RealType {
                            if (own[i] != 1) return RealType(0);
                            bool opening = (aIn[i]*aIn[i] > RealType(0)) || (aOut[i]*aOut[i] > RealType(0));
                            return (opening == wantOpening) ? fabs(ph[i]) : RealType(0);
                        }, RealType(0), thrust::maximum<RealType>());
                };
                std::cout << "  [ofs-dbg4] phi|max opening=" << std::scientific << phiMaxWhere(true)
                          << " interior=" << phiMaxWhere(false) << std::defaultfloat << "\n";
            }
        }
    }

    // Periodic / opening-flux pump: subtract the global mean so phi is uniquely
    // defined and the constant mode doesn't drift step over step -- where the
    // pressure has no gauge, or (Auto) on the matrix-free DDT path the opening-flux
    // fix (af88fd3d) was made for. With a gauge (prescribed opening pressures, a
    // pin) the shift would move the stored pressure off it (pressureIncrementMean).
    if (s.bcKind == NSStepper<KeyType, RealType, ElementTag>::BCKind::Periodic
        || (s.useOpeningFluxSource && !s.useFaceFlux))
    {
        using Mode = typename NSStepper<KeyType, RealType, ElementTag>::PressureIncrementMean;
        const bool matrixFree = s.pressureSolve == PressureSolveKind::DDT
                                && !(s.solverKind == SolverKind::Hypre && s.nnzDDT > 0);
        const bool gauged = pressureHasGauge(s);
        bool remove       = true;
        if (s.pressureIncrementMean == Mode::Auto) remove = matrixFree || !gauged;
        if (s.pressureIncrementMean == Mode::Never)
        {
            int pinned = s.pressurePinDof >= 0 ? 1 : 0;
            MPI_Allreduce(MPI_IN_PLACE, &pinned, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
            remove = !gauged && !pinned;
        }
        if (remove) mars::fem::removeMean<RealType>(s.domain, s.d_phi, MPI_COMM_WORLD);
    }

    // Sync ghosts of phi -- needed by both the gradient (face donors) and the
    // pressure update on owned nodes that read ghost slots only for VTU.
    s.domain.exchangeNodeHalo(s.d_phi);

    // Periodic: broadcast phi master->slave so the corrector's grad(phi) reads
    // a periodic field. Without this, grad(phi) is asymmetric at the periodic
    // boundary, the corrector produces a non-divergence-free u^{n+1}, and the
    // next pressure source is correspondingly biased.
    if (s.bcKind == NSStepper<KeyType, RealType, ElementTag>::BCKind::Periodic && s.periodicMap)
    {
        int blk = 256, grd = int((s.nodeCount + blk - 1) / blk);
        mars::fem::periodicBroadcastKernel<<<grd, blk>>>(
            s.periodicMap->d_periodicPartner.data(), s.nodeCount, s.d_phi.data());
        cudaDeviceSynchronize();
        s.domain.exchangeNodeHalo(s.d_phi);
    }
}

// -------------------------------------------------------------------------
// Step 4: CORRECTOR + pressure update + divergence diagnostic.
//   q^{n+1} = q** - (dt/rho) (grad phi)_q  on interior
//   q^{n+1} = qTarget                       on boundary (already correct)
// Divergence of the Rhie-Chow-CORRECTED face flux, not the plain nodal flux.
// This is the operator the pressure solve actually drives to zero when RC is on.
// The plain divMaxAndRmsOwned still "sees" the checkerboard mode that RC has
// decoupled from the flux, so it can stay O(1) even when RC works -- use THIS
// to tell whether RC is doing its job. tau matches the solve (s.rhieChowTau or
// dt/rho). Returns roundoff-level max when the projection is consistent.
// Divergence of the VMS/Rhie-Chow STABILIZED flux at u^{n+1} -- the quantity the pressure solve
// actually drives to zero, and the one a finite-volume code reports.
//
// NOT an acceptance residual. This norm is INTERIOR-ONLY (maxOwnedInteriorAbs / rmsOwnedInterior1
// both skip velocity- and pressure-Dirichlet DOFs), so it cannot certify a boundary-coupled
// formulation: the average-pressure outlet needs ALL owned continuity equations plus the matching
// boundary flux. Use it as a report, not as the thing a solve is stopped on.
//
// This matters more than it looks. `lastDivMax` is div of the RAW nodal velocity, and with any
// Rhie-Chow stabilization that equals -S by construction: the conserved quantity is the stabilized
// mass flux, not the reconstructed nodal velocity, and the nodal velocity is never exactly
// divergence-free in ANY code that uses RC -- OpenAccel included. Every VMS measurement in this
// project up to 2026-09-08 read the raw number (div*L/U = 2338 against a 2.16 baseline) and
// concluded mass conservation was destroyed. That the nodal velocity carries -S follows from RC
// itself (the correction lands on the FLUX), so it holds for any RC code. What is NOT verified is
// the stronger claim that OpenAccel reports the flux divergence rather than this one -- their
// source was not available to check, unlike every other OpenAccel reference in this file, which
// carries a file:line. Do not cite this comment as evidence about their diagnostics.
template<typename KeyType, typename RealType, typename ElementTag>
inline void divMaxVmsOwned(NSStepper<KeyType, RealType, ElementTag>& s, RealType dt, RealType rho,
                           RealType& outMax, RealType& outRms)
{
    outMax = 0; outRms = 0;
    if constexpr (!std::is_same_v<ElementTag, TetTag>) { return; }
    else
    {
    const auto& d_own  = s.domain.getNodeOwnershipMap();
    const auto& d_conn = s.domain.getElementToNodeConnectivity();
    auto cp = connPtrs<ElementTag, KeyType>(d_conn);
    const size_t startElem = s.domain.startIndex();
    const size_t numLocal  = s.domain.localElementCount();
    const int eBlocks    = numLocal > 0 ? int((numLocal + s.blockSize - 1) / s.blockSize) : 0;
    const int nodeBlocks = (s.nodeCount + s.blockSize - 1) / s.blockSize;

    // The SAME state the assembly uses: the nodal coefficient with relaxU folded in (not a scalar
    // tau), the halo-complete predictor gradient, and the same smooth-term option. Substituting a
    // scalar coefficient and forcing keepSmooth on made this report a DIFFERENT flux from the one
    // the solve drives to zero, which is the whole reason to have the diagnostic.
    // READ the step's frozen context. Rebuilding here would sample p AFTER the corrector and
    // report a state the solve never used.
    const VmsFluxCtx<RealType>& ctx = s.vmsCtx;
    if (!ctx.valid) return;
    const bool keepSmooth = ctx.keepSmooth;

    cstone::DeviceVector<RealType> d_divAcc(s.nodeCount, RealType(0));
    if (eBlocks > 0)
    {
        // mDotPrev = nullptr: this is a measurement, it must not disturb the stored flux history.
        computeDivergenceVMSTetKernel<KeyType, RealType><<<eBlocks, s.blockSize>>>(
            cp[0], cp[1], cp[2], cp[3],
            s.d_u.data(), s.d_v.data(), s.d_w.data(),
            s.d_p.data(),
            ctx.Gx.data(), ctx.Gy.data(), ctx.Gz.data(),
            s.domain.getNodeX().data(), s.domain.getNodeY().data(), s.domain.getNodeZ().data(),
            s.d_areaVec_x.data(), s.d_areaVec_y.data(), s.d_areaVec_z.data(),
            ctx.tauScalar,
            (ctx.tauNode.size() == s.nodeCount ? ctx.tauNode.data() : nullptr),
            keepSmooth,
            // massURF=1 with a null history: this is the RAW residual, and it must never write
            // mDotPrev -- a report may not advance state. With --relax-mass at its 1.0 default the
            // raw and accepted fluxes coincide; they do not if anyone sets it.
            RealType(1), nullptr,
            (s.d_isBdryNode.size() == s.nodeCount ? s.d_isBdryNode.data() : nullptr),
            d_divAcc.data(), startElem, numLocal);
        cudaDeviceSynchronize();
    }
    s.domain.reverseExchangeNodeHaloAdd(d_divAcc);
    cstone::DeviceVector<RealType> d_divNorm(s.nodeCount, RealType(0));
    normalizeDivergencePerNodeKernel<RealType><<<nodeBlocks, s.blockSize>>>(
        d_divAcc.data(), s.d_massNode.data(), s.d_node_to_dof.data(), d_own.data(),
        d_divNorm.data(), s.nodeCount);
    cudaDeviceSynchronize();
    outMax = maxOwnedInteriorAbs<KeyType, RealType, ElementTag>(s, d_divNorm);
    // outRms was initialized to 0 and never computed, so every VMS RMS ever printed was a zero.
    outRms = rmsOwnedInterior1<KeyType, RealType, ElementTag>(s, d_divNorm);
    }
}

template<typename KeyType, typename RealType, typename ElementTag>
inline void divMaxRhieChowOwned(NSStepper<KeyType, RealType, ElementTag>& s,
                                RealType dt, RealType rho,
                                RealType& outMax, RealType& outRms)
{
    const auto& d_own  = s.domain.getNodeOwnershipMap();
    const auto& d_conn = s.domain.getElementToNodeConnectivity();
    auto cp = connPtrs<ElementTag, KeyType>(d_conn);
    const KeyType* c0 = cp[0]; const KeyType* c1 = cp[1];
    const KeyType* c2 = cp[2]; const KeyType* c3 = cp[3];
    const KeyType* c4 = nullptr; const KeyType* c5 = nullptr;
    const KeyType* c6 = nullptr; const KeyType* c7 = nullptr;
    if constexpr (std::is_same_v<ElementTag, HexTag>) { c4 = cp[4]; c5 = cp[5]; c6 = cp[6]; c7 = cp[7]; }
    size_t startElem = s.domain.startIndex();
    size_t numLocal  = s.domain.localElementCount();
    int eBlocks = numLocal > 0 ? int((numLocal + s.blockSize - 1) / s.blockSize) : 0;
    int nodeBlocks = (s.nodeCount + s.blockSize - 1) / s.blockSize;

    RealType tauRC = s.rhieChowTau;
    if (tauRC <= 0) tauRC = dt / rho;
    const auto& d_x = s.domain.getNodeX();
    const auto& d_y = s.domain.getNodeY();
    const auto& d_z = s.domain.getNodeZ();

    cstone::DeviceVector<RealType> d_divAcc(s.nodeCount, RealType(0));
    if (eBlocks > 0) {
        computeDivergenceRhieChowKernel<KeyType, RealType, ElementTag><<<eBlocks, s.blockSize>>>(
            c0, c1, c2, c3, c4, c5, c6, c7,
            s.d_u.data(), s.d_v.data(), s.d_w.data(),
            s.d_p.data(),
            s.d_gradPx.data(), s.d_gradPy.data(), s.d_gradPz.data(),
            d_x.data(), d_y.data(), d_z.data(),
            s.d_areaVec_x.data(), s.d_areaVec_y.data(), s.d_areaVec_z.data(),
            tauRC, d_divAcc.data(), startElem, numLocal);
        cudaDeviceSynchronize();
    }
    s.domain.reverseExchangeNodeHaloAdd(d_divAcc);
    cstone::DeviceVector<RealType> d_divNorm(s.nodeCount, RealType(0));
    normalizeDivergencePerNodeKernel<RealType><<<nodeBlocks, s.blockSize>>>(
        d_divAcc.data(), s.d_massNode.data(),
        s.d_node_to_dof.data(), d_own.data(),
        d_divNorm.data(), s.nodeCount);
    cudaDeviceSynchronize();
    outMax = maxOwnedInteriorAbs<KeyType, RealType, ElementTag>(s, d_divNorm);
    outRms = rmsOwnedInterior1<KeyType, RealType, ElementTag>(s, d_divNorm);
}

//   p^{n+1} = p^n + phi
// grad(phi) computed once via the same B.4 kernel, applied per-component.
// Writes s.lastDivMax for monitoring.
// -------------------------------------------------------------------------
template<typename KeyType, typename RealType, typename ElementTag>
void compute_pressure_increment_gradient(NSStepper<KeyType, RealType, ElementTag>& s, bool report_rms)
{
    auto finish_launch = [&] {
        if (s.outletBeta < RealType(0)) { cudaDeviceSynchronize(); return; }
        const cudaError_t error = cudaGetLastError();
        if (error != cudaSuccess)
        {
            std::cerr << "ERROR: outlet increment gradient: " << cudaGetErrorString(error) << '\n';
            MPI_Abort(MPI_COMM_WORLD, 1);
        }
    };
    const auto& d_nodeOwnership = s.ownershipMap();
    const auto& d_conn          = s.domain.getElementToNodeConnectivity();
    // connPtrs gives NodesPerElem pointers; c4..c7 stay nullptr for tet (the
    // templated Phase-1 kernels read c0..c3 only when ElementTag==TetTag).
    auto cp = connPtrs<ElementTag, KeyType>(d_conn);
    const KeyType* c0 = cp[0]; const KeyType* c1 = cp[1];
    const KeyType* c2 = cp[2]; const KeyType* c3 = cp[3];
    const KeyType* c4 = nullptr; const KeyType* c5 = nullptr;
    const KeyType* c6 = nullptr; const KeyType* c7 = nullptr;
    if constexpr (std::is_same_v<ElementTag, HexTag>) { c4 = cp[4]; c5 = cp[5]; c6 = cp[6]; c7 = cp[7]; }
    // OWNED-only per-element scatter (proven-green pattern, commit 5da5d6a).
    // Looping owned+halo here would DOUBLE-COUNT shared rank-boundary faces
    // because the halo element on this rank is the same physical element the
    // owning rank already scatters; reverseExchangeNodeHaloAdd then folds the
    // ghost-side contribution back to owner, giving 2x at shared faces and 4x
    // at shared corners.
    const size_t startElem = s.domain.startIndex();
    const size_t numLocal  = s.domain.localElementCount();
    const int nodeBlocks   = (s.nodeCount + s.blockSize - 1) / s.blockSize;
    const int eBlocks      = numLocal > 0 ? int((numLocal + s.blockSize - 1) / s.blockSize) : 0;
    cstone::DeviceVector<RealType> d_local_x, d_local_y, d_local_z;
    auto& d_gxAcc = s.outletBeta >= RealType(0) ? s.d_outlet_gradient_acc_x : d_local_x;
    auto& d_gyAcc = s.outletBeta >= RealType(0) ? s.d_outlet_gradient_acc_y : d_local_y;
    auto& d_gzAcc = s.outletBeta >= RealType(0) ? s.d_outlet_gradient_acc_z : d_local_z;
    for (auto* accumulator : {&d_gxAcc, &d_gyAcc, &d_gzAcc})
    {
        accumulator->resize(s.nodeCount);
        if (s.nodeCount > 0)
            thrust::fill(thrust::device, thrust::device_pointer_cast(accumulator->data()),
                         thrust::device_pointer_cast(accumulator->data() + s.nodeCount), RealType(0));
    }
    // DDT mode MUST use the divT gradient (= literal D^T) to keep the
    // projection identity D u^{n+1} = 0 algebraically exact. K mode keeps
    // the legacy SCS gradient unless --experimental-divT overrides.
    const bool useDivT = (s.pressureSolve == PressureSolveKind::DDT) || !s.useLegacyGradient;
    // FEM-consistent corrector gradient (tet-only, --pressure-k): the
    // adjoint of the weak divergence runPressureSolveStep fed to K. Must
    // override both SCS variants -- the pair contracts only together.
    const bool useFemGrad = s.useFemProjection && std::is_same_v<ElementTag, TetTag>;
    if (eBlocks > 0)
    {
        if (useFemGrad)
        {
            // phi ghosts are current (exchangeNodeHalo at the end of
            // runPressureSolveStep), so ghost-node reads are valid.
            computeFemGradientTetKernel<KeyType, RealType><<<eBlocks, s.blockSize>>>(
                c0, c1, c2, c3,
                s.d_phi.data(),
                s.domain.getNodeX().data(), s.domain.getNodeY().data(), s.domain.getNodeZ().data(),
                d_gxAcc.data(), d_gyAcc.data(), d_gzAcc.data(),
                startElem, numLocal);
        }
        else if (!useDivT)
        {
            computeGradientPerNodeKernel<KeyType, RealType, ElementTag><<<eBlocks, s.blockSize>>>(
                c0, c1, c2, c3, c4, c5, c6, c7,
                s.d_phi.data(),
                s.d_areaVec_x.data(), s.d_areaVec_y.data(), s.d_areaVec_z.data(),
                d_gxAcc.data(), d_gyAcc.data(), d_gzAcc.data(),
                startElem, numLocal);
        }
        else
        {
            applyDivTransposePerNodeKernel<KeyType, RealType, ElementTag><<<eBlocks, s.blockSize>>>(
                c0, c1, c2, c3, c4, c5, c6, c7,
                s.d_phi.data(),
                s.d_areaVec_x.data(), s.d_areaVec_y.data(), s.d_areaVec_z.data(),
                d_gxAcc.data(), d_gyAcc.data(), d_gzAcc.data(),
                startElem, numLocal);
        }
        finish_launch();
    }
    s.domain.reverseExchangeNodeHaloAdd(d_gxAcc);
    s.domain.reverseExchangeNodeHaloAdd(d_gyAcc);
    s.domain.reverseExchangeNodeHaloAdd(d_gzAcc);
    maybePeriodicSum<KeyType, RealType, ElementTag>(s, d_gxAcc);
    maybePeriodicSum<KeyType, RealType, ElementTag>(s, d_gyAcc);
    maybePeriodicSum<KeyType, RealType, ElementTag>(s, d_gzAcc);
    if (nodeBlocks > 0)
    {
        normalizeGradientPerNodeKernel<RealType><<<nodeBlocks, s.blockSize>>>(
            d_gxAcc.data(), d_gyAcc.data(), d_gzAcc.data(),
            s.d_massNode.data(),
            s.d_node_to_dof.data(), d_nodeOwnership.data(),
            s.d_gradPhix.data(), s.d_gradPhiy.data(), s.d_gradPhiz.data(),
            s.nodeCount);
        finish_launch();
    }
    // applyDivTransposePerNodeKernel integrates to -V*grad (validator-
    // confirmed by mars_amr_ddt.cu --test=sign), so M^{-1} D^T phi = -grad.
    // The corrector kernel expects gradPhiq = +grad. Flip sign in place.
    // The SCS-gradient and FEM-gradient paths produce +grad already, so no
    // flip there (the FEM accumulator is +(V/4)*grad per element).
    if (useDivT && !useFemGrad && nodeBlocks > 0)
    {
        negateThreeOwnedKernel<RealType><<<nodeBlocks, s.blockSize>>>(
            s.d_gradPhix.data(), s.d_gradPhiy.data(), s.d_gradPhiz.data(),
            s.d_node_to_dof.data(), d_nodeOwnership.data(), s.nodeCount);
        finish_launch();
    }
    // Increment form, trace frozen: (G_v phi)_i = (G_0 phi)_i - phi_i * a_o,i / V_i.
    addOutletGradientTerm<KeyType, RealType, ElementTag>(
        s, s.d_phi, nullptr, s.d_gradPhix, s.d_gradPhiy, s.d_gradPhiz);
    if (report_rms)
        s.lastGradPhiRms = rmsOwnedInterior3<KeyType, RealType, ElementTag>(
            s, s.d_gradPhix, s.d_gradPhiy, s.d_gradPhiz);
}

// =============================================================================
// Penalised projection. A Brinkman penalty (W / eta on the velocity diagonal) acts on the implicit
// velocity solve; for the correction to see it too, the momentum row at u^{n+1} gives
//
//   u^{n+1} = u** - (dtEff / rho) beta grad(phi),   beta = c V / (c V + W / eta),   c = 1 / dtEff,
//
// and the pressure equation takes the same coefficient, div(beta grad(phi)). beta is 1 where no
// penalty acts. The Galerkin pressure operator averages it per element (the tet kernel's nodal
// gamma); the corrector scales the nodal gradient. Hypre's Galerkin Laplacian path only.
// =============================================================================
// The inputs are validated before any step (validatePenalisedProjection: W >= 0 and invEta >= 0
// finite, cEff > 0 finite), so the denominator is >= 0. Only 0 / 0, a node without volume and without
// penalty, is given beta = 1; nothing else is masked (a NaN would propagate, not vanish).
template<typename RealType>
__global__ void computePenaltyBetaKernel(const RealType* W, const RealType* V, RealType cEff, RealType invEta,
                                         RealType* beta, size_t n)
{
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    const RealType cV          = cEff * V[i];
    const RealType denominator = cV + W[i] * invEta;
    beta[i] = denominator == RealType(0) ? RealType(1) : cV / denominator;
}

template<typename RealType>
__global__ void scaleGradientByBetaKernel(const RealType* beta, RealType* gx, RealType* gy, RealType* gz, size_t n)
{
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    gx[i] *= beta[i];
    gy[i] *= beta[i];
    gz[i] *= beta[i];
}

// Whether the penalty's W (n values, device memory) has a non-finite or negative entry on this rank.
template<typename RealType>
int penaltyWeightsInvalid(const RealType* d_W, size_t n)
{
    if (n == 0) return 0;
    if (d_W == nullptr) return 1;
    return mars::transformReduce(
        thrust::counting_iterator<size_t>(0), thrust::counting_iterator<size_t>(n),
        [d_W] __device__(size_t i) -> int { return !isfinite(d_W[i]) || d_W[i] < RealType(0); }, 0,
        thrust::maximum<int>());
}

// Whether the stepper's configuration supports the penalised projection: Hypre's assembled Galerkin
// pressure operator (DDT assembled into Apre, or K) on tets or hexes, without MARS_HYPRE_USE_DDT, an
// outlet beta, the FEM projection, the Rhie-Chow/VMS options or the Bochev-Dohrmann stabilization (the
// refreshed operator is rebuilt without it, and how beta should weight it is not settled). Matrix-free
// DDT CG (nnzDDT == 0) never reads the refreshed operator although the corrector would scale its
// gradient.
template<typename KeyType, typename RealType, typename ElementTag>
bool penalisedProjectionSupported(const NSStepper<KeyType, RealType, ElementTag>& s)
{
#ifndef MARS_ENABLE_HYPRE
    return false;
#else
    return (std::is_same_v<ElementTag, TetTag> || std::is_same_v<ElementTag, HexTag>) &&
           s.solverKind == SolverKind::Hypre && !(s.pressureSolve == PressureSolveKind::DDT && s.nnzDDT == 0) &&
           std::getenv("MARS_HYPRE_USE_DDT") == nullptr && s.outletBeta < RealType(0) && !s.useFemProjection &&
           !s.useRhieChow && !s.useVMSStab && !s.useRcImplicit && !s.useRcOnly && !s.stabBochevDohrmann;
#endif
}

// d_W: the penalty's W per local node (owned + ghosts, halo-complete), device memory, finite and
// nonnegative; invEta = 1 / eta, finite and nonnegative. Collective: every rank calls it, and invalid
// input throws std::invalid_argument on every rank before anything changes. Call whenever W or eta
// changes; the operator is rebuilt at the next pressure solve.
template<typename KeyType, typename RealType, typename ElementTag>
void setPenalisedProjection(NSStepper<KeyType, RealType, ElementTag>& s, const RealType* d_W, RealType invEta)
{
    int bad = !(std::isfinite(double(invEta)) && invEta >= RealType(0));
    if (!bad) bad = penaltyWeightsInvalid(d_W, s.nodeCount);
    int global = 0;
    MPI_Allreduce(&bad, &global, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if (global)
        throw std::invalid_argument("setPenalisedProjection requires finite, nonnegative W on every local node "
                                    "and a finite, nonnegative invEta");
    s.d_penaltyW.resize(s.nodeCount);
    s.d_penaltyBeta.resize(s.nodeCount);
    if (s.nodeCount > 0)
        cudaCheckCall(cudaMemcpy(s.d_penaltyW.data(), d_W, s.nodeCount * sizeof(RealType), cudaMemcpyDeviceToDevice));
    s.penaltyInvEta       = invEta;
    s.penalisedProjection = true;
    s.penaltyBetaDirty    = true;
}

// The projection's effective step: dt, or 2 dt / 3 once BDF2 is active (its first step is BDF1).
template<typename KeyType, typename RealType, typename ElementTag>
RealType penaltyEffectiveDt(const NSStepper<KeyType, RealType, ElementTag>& s, RealType dt)
{
    const bool bdf2Active = (s.useBdf2 && s.bdfStep >= 1 && s.d_valuesVel_bdf2.size() > 0);
    return bdf2Active ? (RealType(2) * dt / RealType(3)) : dt;
}

// Before a step changes anything (runNsStep calls it first): the penalty's inputs and the
// configuration, collectively. Throws std::invalid_argument on every rank.
template<typename KeyType, typename RealType, typename ElementTag>
void validatePenalisedProjection(const NSStepper<KeyType, RealType, ElementTag>& s, RealType dt)
{
    if (!s.penalisedProjection) return;
    const RealType dtEff = penaltyEffectiveDt(s, dt);
    int bad = !(std::isfinite(double(dtEff)) && dtEff > RealType(0)) ||
              !(std::isfinite(double(s.penaltyInvEta)) && s.penaltyInvEta >= RealType(0)) ||
              s.d_penaltyW.size() != size_t(s.nodeCount) || s.d_penaltyBeta.size() != size_t(s.nodeCount) ||
              !penalisedProjectionSupported(s);
    if (!bad) bad = penaltyWeightsInvalid(s.d_penaltyW.data(), s.nodeCount);
    int global = 0;
    MPI_Allreduce(&bad, &global, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if (global)
        throw std::invalid_argument("the penalised projection requires a finite positive dt, finite nonnegative W "
                                    "and invEta, and Hypre's assembled Galerkin pressure operator on tets or hexes "
                                    "(no matrix-free DDT CG, MARS_HYPRE_USE_DDT, outlet beta, FEM projection, "
                                    "Rhie-Chow/VMS options or Bochev-Dohrmann stabilization)");
}

// Rebuild beta and the pressure matrix when W, eta or dtEff changed: the same steps as setup (K with
// gamma = beta, PSPG, the boundary rows), on the unchanged sparsity. Hypre is set up per solve.
template<typename KeyType, typename RealType, typename ElementTag>
void refreshPenalisedPressureOperator(NSStepper<KeyType, RealType, ElementTag>& s, RealType dt)
{
    if (!s.penalisedProjection) return;
    const RealType dtEff = penaltyEffectiveDt(s, dt);
    if (!s.penaltyBetaDirty && dtEff == s.penaltyBetaDtEff) return;

    if constexpr (std::is_same_v<ElementTag, TetTag> || std::is_same_v<ElementTag, HexTag>)
    {
        // runNsStep validated the inputs and the configuration (validatePenalisedProjection); a direct
        // caller that did not gets the same refusal.
        validatePenalisedProjection(s, dt);

        const int nodeBlocks = int((s.nodeCount + s.blockSize - 1) / s.blockSize);
        if (s.nodeCount > 0)
        {
            computePenaltyBetaKernel<RealType><<<nodeBlocks, s.blockSize>>>(
                s.d_penaltyW.data(), s.d_massNode.data(), RealType(1) / dtEff, s.penaltyInvEta,
                s.d_penaltyBeta.data(), s.nodeCount);
            cudaCheckError();
            cudaCheckCall(cudaDeviceSynchronize());
        }

        if (s.useFaceFlux)
        {
            faceFluxPressureOperator<KeyType, RealType, ElementTag>(s, s.d_penaltyBeta.data());
            s.penaltyBetaDtEff = dtEff;
            s.penaltyBetaDirty = false;
            return;
        }
        assembleLaplacian<KeyType, RealType, ElementTag>(s, s.d_node_to_dof, s.d_valuesPre, s.laplacianVariant,
                                                         s.d_penaltyBeta.data());

        const auto& d_conn          = s.domain.getElementToNodeConnectivity();
        const auto& d_nodeOwnership = s.ownershipMap();
        const RealType tauL = (s.pspgTau > RealType(0)) ? s.pspgTau : s.pspgTauAuto;
        if (std::is_same_v<ElementTag, TetTag> && s.usePSPG && tauL > RealType(0) && s.elementCount > 0)
        {
            int eB = int((s.elementCount + s.blockSize - 1) / s.blockSize);
            assemblePSPGStiffnessTetKernel<KeyType, RealType><<<eB, s.blockSize>>>(
                std::get<0>(d_conn).data(), std::get<1>(d_conn).data(),
                std::get<2>(d_conn).data(), std::get<3>(d_conn).data(),
                s.domain.getNodeX().data(), s.domain.getNodeY().data(), s.domain.getNodeZ().data(),
                s.d_node_to_dof.data(), d_nodeOwnership.data(),
                s.d_rowPtr.data(), s.d_colInd.data(), s.numOwnedDofs,
                tauL, s.d_valuesPre.data(), s.elementCount);
            cudaCheckError();
            cudaCheckCall(cudaDeviceSynchronize());
        }

        if (s.numOwnedDofs > 0 && s.d_isPressureBdryDof.size() == size_t(s.numOwnedDofs))
        {
            int dofBlocks = (s.numOwnedDofs + s.blockSize - 1) / s.blockSize;
            enforceBcMatrixKernel<RealType><<<dofBlocks, s.blockSize>>>(
                s.d_isPressureBdryDof.data(), s.d_rowPtr.data(), s.d_colInd.data(),
                s.d_diagPtr.data(), s.d_valuesPre.data(), s.numOwnedDofs);
            cudaCheckError();
            cudaCheckCall(cudaDeviceSynchronize());
        }
        if (s.pressurePinDof >= 0)
        {
            enforcePinRowMatrixKernel<RealType><<<1, 1>>>(
                s.pressurePinDof, s.d_rowPtr.data(), s.d_colInd.data(),
                s.d_diagPtr.data(), s.d_valuesPre.data());
            cudaCheckError();
            cudaCheckCall(cudaDeviceSynchronize());
        }

        // Wrapping copied the values at setup: refresh the matrix Hypre is given.
        if (s.nnz > 0)
            cudaCheckCall(cudaMemcpy(s.Apre.valuesPtr(), s.d_valuesPre.data(), size_t(s.nnz) * sizeof(RealType),
                                     cudaMemcpyDeviceToDevice));
        cudaCheckCall(cudaDeviceSynchronize());
        s.penaltyBetaDtEff = dtEff;
        s.penaltyBetaDirty = false;
    }
    else
    {
        // Refused before the step by validatePenalisedProjection (tets and hexes only).
        validatePenalisedProjection(s, dt);
    }
}

template<typename KeyType, typename RealType, typename ElementTag = HexTag>
void runCorrectorStep(NSStepper<KeyType, RealType, ElementTag>& s, RealType dt, RealType rho)
{
    const auto& d_nodeOwnership = s.ownershipMap();
    const auto& d_conn          = s.domain.getElementToNodeConnectivity();
    // connPtrs gives NodesPerElem pointers; c4..c7 stay nullptr for tet (the
    // templated Phase-1 kernels read c0..c3 only when ElementTag==TetTag).
    auto cp = connPtrs<ElementTag, KeyType>(d_conn);
    const KeyType* c0 = cp[0]; const KeyType* c1 = cp[1];
    const KeyType* c2 = cp[2]; const KeyType* c3 = cp[3];
    const KeyType* c4 = nullptr; const KeyType* c5 = nullptr;
    const KeyType* c6 = nullptr; const KeyType* c7 = nullptr;
    if constexpr (std::is_same_v<ElementTag, HexTag>) { c4 = cp[4]; c5 = cp[5]; c6 = cp[6]; c7 = cp[7]; }
    // OWNED-only per-element scatter (proven-green pattern, commit 5da5d6a).
    // Looping owned+halo here would DOUBLE-COUNT shared rank-boundary faces
    // because the halo element on this rank is the same physical element the
    // owning rank already scatters; reverseExchangeNodeHaloAdd then folds the
    // ghost-side contribution back to owner, giving 2x at shared faces and 4x
    // at shared corners.
    const size_t startElem = s.domain.startIndex();
    const size_t numLocal  = s.domain.localElementCount();
    const int nodeBlocks   = (s.nodeCount + s.blockSize - 1) / s.blockSize;
    const int eBlocks      = numLocal > 0 ? int((numLocal + s.blockSize - 1) / s.blockSize) : 0;
    const RealType invRho  = RealType(1) / rho;
    // BDF2: corrector projection scaling matches the predictor's effective dt.
    // BDF1: u^{n+1} = u** - (dt/rho) grad(phi)
    // BDF2: u^{n+1} = u** - (2*dt/(3*rho)) grad(phi)
    const bool bdf2ActiveCorr = (s.useBdf2 && s.bdfStep >= 1 && s.d_valuesVel_bdf2.size() > 0);
    const RealType dtEff      = bdf2ActiveCorr ? (RealType(2) * dt / RealType(3)) : dt;

    // grad(s.d_phi) -> s.d_gradPhix/y/z. A lambda (was a plain scope) so the
    // PISO inner loop below can re-run it once per extra corrector pass; the
    // single immediate call keeps nCorrectors==1 kernel-for-kernel identical.
    auto computeGradPhi = [&] ()
    {
        compute_pressure_increment_gradient<KeyType, RealType, ElementTag>(s);
        if (s.useFaceFlux)
            faceFluxCloseGradient<KeyType, RealType, ElementTag>(
                s, s.d_phi.data(),
                s.d_faceFluxTargetDelta.size() == size_t(s.numOwnedDofs) && s.nCorrectors <= 1 ? s.d_faceFluxTargetDelta.data() : nullptr,
                s.d_gradPhix, s.d_gradPhiy, s.d_gradPhiz);
        if (s.penalisedProjection && s.nodeCount > 0)
        {
            scaleGradientByBetaKernel<RealType><<<nodeBlocks, s.blockSize>>>(
                s.d_penaltyBeta.data(), s.d_gradPhix.data(), s.d_gradPhiy.data(), s.d_gradPhiz.data(), s.nodeCount);
            cudaCheckError();
            cudaDeviceSynchronize();
        }
    };
    computeGradPhi();

    auto runCorrector = [&] (cstone::DeviceVector<RealType>& qOut,
                              cstone::DeviceVector<RealType>& qStarStar,
                              cstone::DeviceVector<RealType>& gradPhiq,
                              cstone::DeviceVector<RealType>& qTarget)
    {
        applyCorrectorPerNodeKernel<RealType><<<nodeBlocks, s.blockSize>>>(
            qOut.data(), qStarStar.data(), gradPhiq.data(), qTarget.data(),
            s.d_isBdryDof.data(),
            s.d_isOpenFaceNode.size() == s.nodeCount
                ? s.d_isOpenFaceNode.data() : nullptr,
            s.d_node_to_dof.data(),
            d_nodeOwnership.data(), dtEff, invRho, s.nodeCount, s.numOwnedDofs);
        cudaDeviceSynchronize();
    };

    runCorrector(s.d_u, s.d_uStarStar, s.d_gradPhix, s.d_uTarget);
    runCorrector(s.d_v, s.d_vStarStar, s.d_gradPhiy, s.d_vTarget);
    runCorrector(s.d_w, s.d_wStarStar, s.d_gradPhiz, s.d_wTarget);

    // Face-flux projection: F = F* - (dtEff/rho) beta_f (grad phi)^K_f . A on every local element
    // (phi is halo-complete after the pressure solve), then each control volume's balance.
    if (s.useFaceFlux)
    {
        const auto c = faceFluxConn(s);
        if (s.elementCount > 0)
        {
            faceFluxCorrectKernel<KeyType, RealType, ElementTag><<<int((s.elementCount + s.blockSize - 1) / s.blockSize), s.blockSize>>>(
                c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7], s.domain.getNodeX().data(), s.domain.getNodeY().data(),
                s.domain.getNodeZ().data(), s.d_phi.data(), s.penalisedProjection ? s.d_penaltyBeta.data() : nullptr,
                s.d_areaVec_x.data(), s.d_areaVec_y.data(), s.d_areaVec_z.data(), dtEff * invRho, s.d_faceFlux.data(),
                s.elementCount);
            cudaDeviceSynchronize();
        }
        cstone::DeviceVector<RealType> balance;
        faceFluxDivergence<KeyType, RealType, ElementTag>(s, balance);
        faceFluxAddOutletFlux<KeyType, RealType, ElementTag>(s, s.d_u.data(), s.d_v.data(), s.d_w.data(), balance);
        // ... and the other openings' flux, as the pressure RHS took it (inlet included).
        if (s.d_faceFluxOpeningSource.size() == s.nodeCount && s.nodeCount > 0)
            thrust::transform(thrust::device, thrust::device_pointer_cast(balance.data()),
                              thrust::device_pointer_cast(balance.data() + s.nodeCount),
                              thrust::device_pointer_cast(s.d_faceFluxOpeningSource.data()),
                              thrust::device_pointer_cast(balance.data()), thrust::plus<RealType>());
        faceFluxFreeRowNorms<KeyType, RealType, ElementTag>(s, balance, s.lastFaceFluxDivMax, s.lastFaceFluxDivSum, true);
        if (s.d_pPhiTargetDof.size() == size_t(s.numOwnedDofs)) s.d_faceFluxTargetPrev = s.d_pPhiTargetDof;
    }

    // ---- PISO inner pressure corrections (--correctors=N, FEM path only) ----
    // One K-solve contracts the weak divergence only ~0.5-0.6x; iterating
    // div -> solve -> correct on the CURRENT iterate shrinks the per-step
    // residual ~0.5x per pass (2-3 passes -> ~10-25% of one pass's leftover),
    // turning the ~1.2-1.3x/step compound into a contraction. nCorrectors==1
    // (default) skips this block entirely -- byte-identical single correction.
    // NOTE: assumes the rhs=0 pin / pressure-Dirichlet BC of the --pressure-k
    // workflow. The pumpDp>0 lift (rhs = target - p^n) would re-add the full
    // head every pass since p^n only updates after the loop -- the driver
    // warns on that combination.
    const bool femPiso = s.useFemProjection && std::is_same_v<ElementTag, TetTag>
                         && s.nCorrectors > 1;
    if (femPiso)
    {
        // FEM-divergence residual print: the full weak divergence of the
        // corrected iterate -- volume term plus opening surface term (or the
        // prescribed source, when that is what is selected) -- i.e. the exact
        // source the next solve would see. The [ns-dbg CORR] div_max is
        // the SCS divergence, misleading for the FEM path; this is the honest
        // inner-contraction signal (expect |div| to shrink ~0.5x per pass).
        // Gated like the ns-dbg prints (first-steps window) or
        // MARS_SOLVE_TRACE; collectives on all ranks, print on rank 0.
        const bool femDbg = (g_nsDebugStepsLeft > 0)
                            || (std::getenv("MARS_SOLVE_TRACE") != nullptr);
        auto sumOwnedPiso = [&] (const RealType* p) -> RealType {
            RealType loc = mars::transformReduce(thrust::counting_iterator<size_t>(0),
                thrust::counting_iterator<size_t>(s.nodeCount),
                [own = d_nodeOwnership.data(), p] __device__ (size_t i) -> RealType {
                    return (own[i] == 1) ? p[i] : RealType(0); },
                RealType(0), thrust::plus<RealType>());
            RealType g = 0;
            MPI_Datatype mt = std::is_same<RealType, double>::value ? MPI_DOUBLE : MPI_FLOAT;
            MPI_Allreduce(&loc, &g, 1, mt, MPI_SUM, MPI_COMM_WORLD);
            return g;
        };
        auto femDivPrint = [&] (int k)
        {
            cstone::DeviceVector<RealType> d_divChk(s.nodeCount, RealType(0));
            if (eBlocks > 0)
            {
                computeFemDivergenceTetKernel<KeyType, RealType><<<eBlocks, s.blockSize>>>(
                    c0, c1, c2, c3,
                    s.d_u.data(), s.d_v.data(), s.d_w.data(),
                    s.domain.getNodeX().data(), s.domain.getNodeY().data(), s.domain.getNodeZ().data(),
                    d_divChk.data(), startElem, numLocal);
                cudaDeviceSynchronize();
            }
            // Same two halves as the real build, or the print would report a
            // divergence the solve never sees.
            if (femOpeningSurfaceActive<KeyType, RealType, ElementTag>(s))
                addFemOpeningSurfaceTerm<KeyType, RealType, ElementTag>(
                    s, s.d_u.data(), s.d_v.data(), s.d_w.data(), d_divChk);
            s.domain.reverseExchangeNodeHaloAdd(d_divChk);
            maybePeriodicSum<KeyType, RealType, ElementTag>(s, d_divChk);
            if (s.useOpeningFluxSource
                && s.d_femFluxWin.size() == s.nodeCount
                && s.d_femFluxWout.size() == s.nodeCount)
            {
                // same ramp/oScale recipe as the solve; the source is fixed
                // within the step, only the interior part changes.
                const RealType ramp = (s.uinfBase > RealType(0)) ? (s.Uinf / s.uinfBase)
                                                                 : RealType(1);
                RealType Qin    = ramp * sumOwnedPiso(s.d_femFluxWin.data());
                RealType Qout   = sumOwnedPiso(s.d_femFluxWout.data());
                RealType oScale = (std::fabs(Qout) > RealType(0)) ? (-Qin / Qout) : RealType(0);
                addConsistentOpeningFluxKernel<RealType><<<nodeBlocks, s.blockSize>>>(
                    ramp, oScale,
                    s.d_femFluxWin.data(), s.d_femFluxWout.data(),
                    d_nodeOwnership.data(), d_divChk.data(), s.nodeCount);
                cudaDeviceSynchronize();
            }
            // Normalize to physical div (1/s). Reduce over ALL owned DOF rows,
            // boundary included: the opening source lives on boundary rows and
            // its progressive cancellation by the developing inflow IS the
            // contraction being watched.
            cstone::DeviceVector<RealType> d_divChkN(s.nodeCount, RealType(0));
            normalizeDivergencePerNodeKernel<RealType><<<nodeBlocks, s.blockSize>>>(
                d_divChk.data(), s.d_massNode.data(),
                s.d_node_to_dof.data(), d_nodeOwnership.data(),
                d_divChkN.data(), s.nodeCount);
            cudaDeviceSynchronize();
            const uint8_t* ownP = d_nodeOwnership.data();
            const int* dofP     = s.d_node_to_dof.data();
            const RealType* dP  = d_divChkN.data();
            RealType locMax = mars::transformReduce(thrust::counting_iterator<size_t>(0),
                thrust::counting_iterator<size_t>(s.nodeCount),
                [ownP, dofP, dP] __device__ (size_t i) -> RealType {
                    return (ownP[i] == 1 && dofP[i] >= 0) ? fabs(dP[i]) : RealType(0); },
                RealType(0), thrust::maximum<RealType>());
            RealType locSq = mars::transformReduce(thrust::counting_iterator<size_t>(0),
                thrust::counting_iterator<size_t>(s.nodeCount),
                [ownP, dofP, dP] __device__ (size_t i) -> RealType {
                    if (ownP[i] != 1 || dofP[i] < 0) return RealType(0);
                    RealType q = dP[i]; return q * q; },
                RealType(0), thrust::plus<RealType>());
            long long locCnt = mars::transformReduce(thrust::counting_iterator<size_t>(0),
                thrust::counting_iterator<size_t>(s.nodeCount),
                [ownP, dofP] __device__ (size_t i) -> long long {
                    return (ownP[i] == 1 && dofP[i] >= 0) ? 1LL : 0LL; },
                0LL, thrust::plus<long long>());
            MPI_Datatype mt = std::is_same<RealType, double>::value ? MPI_DOUBLE : MPI_FLOAT;
            RealType gMax = 0, gSq = 0;
            long long gCnt = 0;
            MPI_Allreduce(&locMax, &gMax, 1, mt, MPI_MAX, MPI_COMM_WORLD);
            MPI_Allreduce(&locSq,  &gSq,  1, mt, MPI_SUM, MPI_COMM_WORLD);
            MPI_Allreduce(&locCnt, &gCnt, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
            if (s.rank == 0)
                std::cout << "    [fem-div k=" << k << " |div|max=" << std::scientific
                          << std::setprecision(3) << gMax
                          << " rms=" << (gCnt > 0 ? std::sqrt(gSq / RealType(gCnt)) : RealType(0))
                          << std::defaultfloat << "]\n";
        };
        auto exchangeUVW = [&] ()
        {
            s.domain.exchangeNodeHalo(s.d_u);
            s.domain.exchangeNodeHalo(s.d_v);
            s.domain.exchangeNodeHalo(s.d_w);
        };
        // phi_1 is already applied to u above; accumulate it and iterate. Each
        // phi_k leaves the solve mean-removed + halo-exchanged, so slotwise
        // accumulation over owned AND ghost entries stays halo-consistent --
        // the total needs no extra exchange.
        cstone::DeviceVector<RealType> d_phiTotal(s.nodeCount);
        thrust::copy(thrust::device,
                     thrust::device_pointer_cast(s.d_phi.data()),
                     thrust::device_pointer_cast(s.d_phi.data() + s.nodeCount),
                     thrust::device_pointer_cast(d_phiTotal.data()));
        for (int k = 2; k <= s.nCorrectors; ++k)
        {
            // ghosts of the just-corrected iterate: the weak-divergence scatter
            // reads neighbor nodes of owned elements (mirrors u** being
            // halo-complete when the single-pass build runs).
            exchangeUVW();
            if (femDbg) femDivPrint(k - 1);
            // Same Hypre K path, same pin/BC RHS handling, fresh xVec=0 warm
            // start (allocated + memset inside). The opening-flux source is
            // added EVERY pass: the prescribed boundary flux is a property of
            // the BC, constant within the step -- what contracts is the
            // interior+source SUM. s.lastPressureIters is overwritten per
            // pass, so cg_p reports the LAST inner pass's count.
            runPressureSolveStep<KeyType, RealType, ElementTag>(
                s, dt, rho, s.d_u.data(), s.d_v.data(), s.d_w.data());
            computeGradPhi();
            // In place: q <- q - (dtEff/rho) grad(phi_k). The corrector kernel
            // reads/writes only slot i, so aliasing qOut==qStarStar is safe.
            runCorrector(s.d_u, s.d_u, s.d_gradPhix, s.d_uTarget);
            runCorrector(s.d_v, s.d_v, s.d_gradPhiy, s.d_vTarget);
            runCorrector(s.d_w, s.d_w, s.d_gradPhiz, s.d_wTarget);
            thrust::transform(thrust::device,
                              thrust::device_pointer_cast(d_phiTotal.data()),
                              thrust::device_pointer_cast(d_phiTotal.data() + s.nodeCount),
                              thrust::device_pointer_cast(s.d_phi.data()),
                              thrust::device_pointer_cast(d_phiTotal.data()),
                              thrust::plus<RealType>());
            if (femDbg && k == s.nCorrectors)
            {
                exchangeUVW();   // diagnostic-only ghost refresh for the final residual
                femDivPrint(k);
            }
        }
        // Publish the SUM so the p += phi update below and next step's
        // grad(p^n) predictor see the full increment.
        thrust::copy(thrust::device,
                     thrust::device_pointer_cast(d_phiTotal.data()),
                     thrust::device_pointer_cast(d_phiTotal.data() + s.nodeCount),
                     thrust::device_pointer_cast(s.d_phi.data()));
    }

    // Pressure update + ghost sync (next step's predictor needs ghost p^{n+1}).
    // Standard incremental Chorin: p^{n+1} = p^n + phi.
    updatePressureKernel<RealType><<<nodeBlocks, s.blockSize>>>(
        s.d_p.data(), s.d_phi.data(),
        s.d_node_to_dof.data(), d_nodeOwnership.data(),
        s.nodeCount);
    cudaDeviceSynchronize();

    // Periodic: re-anchor pressure gauge after each cumulative incremental
    // update. The pressure equation has a constant-mode null space; phi has
    // its mean removed each step, but tiny floating-point residual means
    // accumulate through p^{n+1} = p^n + phi, biasing grad(p) in the next
    // predictor and producing an exponential pressure runaway (~1.5x per step
    // observed on cube16 TGV). Removing the mean of p here, once per step,
    // breaks the feedback.
    if (s.bcKind == NSStepper<KeyType, RealType, ElementTag>::BCKind::Periodic)
    {
        mars::fem::removeMean<RealType>(s.domain, s.d_p, MPI_COMM_WORLD);
    }

    // Rotational pressure correction (Timmermans 1996, Guermond & Quartapelle 2000):
    //   p^{n+1} = p^n + phi - nu * div(u**)
    // The -nu*div(u**) term cures Chorin's O(dt^{1/2}) splitting error at boundaries
    // and periodic copies, raising pressure accuracy to O(dt^{3/2}). Strongly
    // recommended for periodic NS, where ordinary incremental Chorin is unstable
    // (no wall dissipation to absorb the splitting error).
    if (s.rotationalPressureCorrection && s.d_divUStar.size() == s.nodeCount)
    {
        const RealType nu = s.nuCached;
        RealType* pPtr            = s.d_p.data();
        const RealType* divPtr    = s.d_divUStar.data();
        const int* dofPtr2        = s.d_node_to_dof.data();
        const uint8_t* ownPtr2    = d_nodeOwnership.data();
        thrust::for_each(thrust::device,
                         thrust::counting_iterator<size_t>(0),
                         thrust::counting_iterator<size_t>(s.nodeCount),
                         [pPtr, divPtr, dofPtr2, ownPtr2, nu] __device__ (size_t i) {
                             if (ownPtr2[i] != 1) return;
                             int dof = dofPtr2[i];
                             if (dof < 0) return;
                             pPtr[i] -= nu * divPtr[i];
                         });
        cudaDeviceSynchronize();
    }

    // FIX-B #3: re-project the FINAL velocity onto the open-face normal -- the
    // corrector's grad(phi) re-adds a tangential component at the open node.
    // Before the final exchange so ghosts publish the projected value.
    if (s.useOpenFaceNormalProj
        && s.d_isOpenFaceNode.size()  == s.nodeCount
        && s.d_inletAreaVecX.size()   == s.nodeCount
        && s.d_outletAreaVecX.size()  == s.nodeCount)
    {
        projectOpenFaceNormalKernel<RealType><<<nodeBlocks, s.blockSize>>>(
            s.d_u.data(), s.d_v.data(), s.d_w.data(),
            s.d_inletAreaVecX.data(), s.d_inletAreaVecY.data(), s.d_inletAreaVecZ.data(),
            s.d_outletAreaVecX.data(), s.d_outletAreaVecY.data(), s.d_outletAreaVecZ.data(),
            s.d_isOpenFaceNode.data(), s.nodeCount);
        cudaDeviceSynchronize();
    }
    // Free-slip walls: the corrector's gradient re-adds a normal component at the slip nodes.
    applySlipWalls(s, s.d_u.data(), s.d_v.data(), s.d_w.data());

    s.domain.exchangeNodeHalo(s.d_u);
    s.domain.exchangeNodeHalo(s.d_v);
    s.domain.exchangeNodeHalo(s.d_w);
    s.domain.exchangeNodeHalo(s.d_p);

    // Periodic broadcast: per-NODE fields drift between slave and master
    // every step because the corrector and pressure update write each owned
    // node independently (DOF compaction makes the linear algebra unique but
    // not the per-node storage). Without this broadcast, slave-side grad(p)
    // in the next predictor reads a drifted pressure, generates an asymmetric
    // pressure-gradient force, and the system blows up around step 30.
    if (s.bcKind == NSStepper<KeyType, RealType, ElementTag>::BCKind::Periodic && s.periodicMap)
    {
        int blk = 256, grd = int((s.nodeCount + blk - 1) / blk);
        const int* d_partner = s.periodicMap->d_periodicPartner.data();
        size_t nN            = s.nodeCount;
        mars::fem::periodicBroadcastKernel<<<grd, blk>>>(d_partner, nN, s.d_u.data());
        mars::fem::periodicBroadcastKernel<<<grd, blk>>>(d_partner, nN, s.d_v.data());
        mars::fem::periodicBroadcastKernel<<<grd, blk>>>(d_partner, nN, s.d_w.data());
        mars::fem::periodicBroadcastKernel<<<grd, blk>>>(d_partner, nN, s.d_p.data());
        cudaDeviceSynchronize();
        s.domain.exchangeNodeHalo(s.d_u);
        s.domain.exchangeNodeHalo(s.d_v);
        s.domain.exchangeNodeHalo(s.d_w);
        s.domain.exchangeNodeHalo(s.d_p);
    }

    // -------------------------------------------------------------------------
    // div_max diagnostic over interior OWNED DOFs. Computes div(u^{n+1}); the
    // projection step's algebraic guarantee is div_max ~ roundoff every step.
    // -------------------------------------------------------------------------
    {
        cstone::DeviceVector<RealType> d_divAccPost(s.nodeCount, RealType(0));
        cstone::DeviceVector<RealType> d_divNorm(s.nodeCount, RealType(0));
        if (eBlocks > 0)
        {
            computeDivergencePerNodeKernel<KeyType, RealType, ElementTag><<<eBlocks, s.blockSize>>>(
                c0, c1, c2, c3, c4, c5, c6, c7,
                s.d_u.data(), s.d_v.data(), s.d_w.data(),
                s.d_areaVec_x.data(), s.d_areaVec_y.data(), s.d_areaVec_z.data(),
                d_divAccPost.data(), startElem, numLocal);
            cudaDeviceSynchronize();
        }
        s.domain.reverseExchangeNodeHaloAdd(d_divAccPost);
        maybePeriodicSum<KeyType, RealType, ElementTag>(s, d_divAccPost);
        normalizeDivergencePerNodeKernel<RealType><<<nodeBlocks, s.blockSize>>>(
            d_divAccPost.data(), s.d_massNode.data(),
            s.d_node_to_dof.data(), d_nodeOwnership.data(),
            d_divNorm.data(), s.nodeCount);
        cudaDeviceSynchronize();

        // Take max |div| over interior owned DOFs (skip boundary -- the boundary
        // divergence picks up the non-zero through-flux of u_lid and is not
        // expected to be zero pointwise). Also skip pressure-Dirichlet DOFs
        // (channel outflow mask): the matrix-free SpMV's identity-row at those
        // slots breaks the local D u = 0 identity by design, so leaving them
        // in the metric reports a meaningless cross-boundary flux that does
        // NOT indicate the interior projection is wrong.
        const uint8_t* ownPtr = d_nodeOwnership.data();
        const int* dofPtr     = s.d_node_to_dof.data();
        const uint8_t* bnd    = s.d_isBdryDof.data();
        const uint8_t* pmask  = (s.d_isPressureBdryDof.size() > 0)
                                ? s.d_isPressureBdryDof.data() : nullptr;
        const RealType* dPtr  = d_divNorm.data();
        RealType localMax = mars::transformReduce(thrust::counting_iterator<size_t>(0),
            thrust::counting_iterator<size_t>(s.nodeCount),
            [ownPtr, dofPtr, bnd, pmask, dPtr] __device__ (size_t i) -> RealType {
                if (ownPtr[i] != 1) return RealType(0);
                int dof = dofPtr[i];
                if (dof < 0)                       return RealType(0);
                if (bnd[dof])                      return RealType(0);
                if (pmask != nullptr && pmask[dof]) return RealType(0);
                return fabs(dPtr[i]);
            }, RealType(0), thrust::maximum<RealType>());

        auto mpiType = std::is_same_v<RealType, double> ? MPI_DOUBLE : MPI_FLOAT;
        RealType globalMax = 0;
        MPI_Allreduce(&localMax, &globalMax, 1, mpiType, MPI_MAX, MPI_COMM_WORLD);
        s.lastDivMax = globalMax;
        // Bulk-interior RMS divergence: dominated by the body of the domain,
        // not the 1-cell ring next to Dirichlet pressure outflow that dominates
        // max. Channel-flow with a wide pressure mask shows RMS << max if the
        // projection is doing its job.
        s.lastDivRms = rmsOwnedInterior1<KeyType, RealType, ElementTag>(s, d_divNorm);

        // DIAGNOSTIC: split div RMS into RANK-BOUNDARY-owned vs INTERIOR-owned
        // nodes. If the multi-rank divergence excess is boundary-localized, the
        // boundary RMS >> interior RMS => a cross-rank halo-completeness bug at
        // shared nodes. If both are inflated equally => a global issue. Builds a
        // per-node boundary mask from the node-halo topology's sendNodeIds_
        // (owned nodes shared with a peer). Runs only when g_nsDebugStepsLeft>0.
        if (s.numRanks > 1 && g_nsDebugStepsLeft > 0)
        {
            cstone::DeviceVector<uint8_t> d_isBndNode(s.nodeCount, uint8_t(0));
            const auto& topo = s.domain.getNodeHaloTopology();
            size_t nSend = topo.sendNodeIds_.size();
            if (nSend > 0)
            {
                const int* snd = topo.sendNodeIds_.data();
                uint8_t* bnd = d_isBndNode.data();
                size_t nn = s.nodeCount;
                thrust::for_each(thrust::device,
                    thrust::counting_iterator<size_t>(0),
                    thrust::counting_iterator<size_t>(nSend),
                    [snd, bnd, nn] __device__ (size_t k) {
                        int nid = snd[k];
                        if (nid >= 0 && size_t(nid) < nn) bnd[nid] = uint8_t(1);
                    });
                cudaDeviceSynchronize();
            }
            const uint8_t* ownPtr = s.ownershipMap().data();
            const int* dofPtr     = s.d_node_to_dof.data();
            const uint8_t* bndPtr = d_isBndNode.data();
            const RealType* dP    = d_divNorm.data();
            // (sumSq, count) for boundary and interior separately.
            auto accum = [&] (bool wantBoundary) {
                RealType locSq = mars::transformReduce(thrust::counting_iterator<size_t>(0),
                    thrust::counting_iterator<size_t>(s.nodeCount),
                    [ownPtr, dofPtr, bndPtr, dP, wantBoundary] __device__ (size_t i) -> RealType {
                        if (ownPtr[i] != 1) return RealType(0);
                        if (dofPtr[i] < 0)  return RealType(0);
                        bool isB = (bndPtr[i] != 0);
                        if (isB != wantBoundary) return RealType(0);
                        RealType q = dP[i]; return q * q;
                    }, RealType(0), thrust::plus<RealType>());
                long long locCnt = mars::transformReduce(thrust::counting_iterator<size_t>(0),
                    thrust::counting_iterator<size_t>(s.nodeCount),
                    [ownPtr, dofPtr, bndPtr, wantBoundary] __device__ (size_t i) -> long long {
                        if (ownPtr[i] != 1) return 0LL;
                        if (dofPtr[i] < 0)  return 0LL;
                        bool isB = (bndPtr[i] != 0);
                        return (isB == wantBoundary) ? 1LL : 0LL;
                    }, 0LL, thrust::plus<long long>());
                auto mt = std::is_same_v<RealType, double> ? MPI_DOUBLE : MPI_FLOAT;
                RealType gSq = 0; long long gCnt = 0;
                MPI_Allreduce(&locSq, &gSq, 1, mt, MPI_SUM, MPI_COMM_WORLD);
                MPI_Allreduce(&locCnt, &gCnt, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
                RealType rms = (gCnt > 0) ? std::sqrt(gSq / RealType(gCnt)) : RealType(0);
                return std::make_pair(rms, gCnt);
            };
            auto bRms = accum(true);
            auto iRms = accum(false);
            if (s.rank == 0)
                std::cout << "    [div-split] boundary RMS=" << std::scientific << std::setprecision(3)
                          << bRms.first << " (" << bRms.second << " nodes)  interior RMS="
                          << iRms.first << " (" << iRms.second << " nodes)  ratio="
                          << (iRms.first > 0 ? bRms.first / iRms.first : RealType(0))
                          << std::defaultfloat << "\n";
        }
    }
    // When RC is on, also report the divergence of the RC-corrected flux -- the
    // operator the pressure solve drives to zero. The plain lastDivMax above can
    // stay O(1) (it still resolves the checkerboard mode RC decoupled from the
    // flux), so lastDivRC is the honest "is RC working" signal.
    if (s.useRhieChow)
    {
        RealType rcMax = 0, rcRms = 0;
        divMaxRhieChowOwned<KeyType, RealType, ElementTag>(s, dt, rho, rcMax, rcRms);
        s.lastDivRC = rcMax;
        s.lastDivRCRms = rcRms;
    }
    // Same for the VMS path, which had no such report -- so every VMS run so far was judged on
    // div of the RAW velocity, which any Rhie-Chow scheme leaves at -S by construction.
    else if (s.useVMSStab)
    {
        RealType rcMax = 0, rcRms = 0;
        divMaxVmsOwned<KeyType, RealType, ElementTag>(s, dt, rho, rcMax, rcRms);
        s.lastDivRC = rcMax;
        s.lastDivRCRms = rcRms;
    }
}

// =============================================================================
// Top-level: chain the four sub-steps. nu is captured by the implicit matrix
// (assembled once at setup time), not used here directly -- but the parameter
// remains for API stability with the original signature.
// =============================================================================
// Max absolute value of an owned-portion device vector (skip NaN; report
// Inf-equivalent if found). Diagnostic only.
template<typename RealType>
inline RealType maxAbsOwned(const cstone::DeviceVector<RealType>& v, size_t n)
{
    if (n == 0) return RealType(0);
    auto bp = thrust::device_pointer_cast(v.data());
    auto mm = mars::transformReduce(
        bp, bp + n,
        [] __device__ (RealType x) -> RealType {
            return isnan(x) ? RealType(-1) : fabs(x);
        },
        RealType(0), thrust::maximum<RealType>());
    return mm;
}

// Kinetic energy over owned nodes weighted by lumped mass. Consistent
// with the projection step's L^2 inner product on the velocity space.
// Returns 0.5 * sum_(i in owned) m_i * (u_i^2 + v_i^2 + w_i^2).
template<typename KeyType, typename RealType, typename ElementTag = HexTag>
inline RealType keOwned(NSStepper<KeyType, RealType, ElementTag>& s,
                        const cstone::DeviceVector<RealType>& du,
                        const cstone::DeviceVector<RealType>& dv,
                        const cstone::DeviceVector<RealType>& dw)
{
    const auto& d_own = s.domain.getNodeOwnershipMap();
    size_t n = s.nodeCount;
    RealType local = mars::transformReduce(thrust::counting_iterator<size_t>(0),
        thrust::counting_iterator<size_t>(n),
        [own = d_own.data(), n2d = s.d_node_to_dof.data(),
         mass = s.d_mass.data(), nOwn = s.numOwnedDofs,
         u = du.data(), v = dv.data(), w = dw.data()] __device__ (size_t i) -> RealType {
            if (own[i] != 1) return RealType(0);
            int dof = n2d[i];
            if (dof < 0 || dof >= nOwn) return RealType(0);
            RealType uu = u[i], vv = v[i], ww = w[i];
            return RealType(0.5) * mass[dof] * (uu * uu + vv * vv + ww * ww);
        }, RealType(0), thrust::plus<RealType>());
    RealType global = 0;
    MPI_Datatype mpi_r = std::is_same<RealType, double>::value ? MPI_DOUBLE : MPI_FLOAT;
    MPI_Allreduce(&local, &global, 1, mpi_r, MPI_SUM, MPI_COMM_WORLD);
    return global;
}

// Net flux of a velocity field through a side-set: sum over OWNED nodes of
// (u . areaVecOutward), with areaVec the per-node outward area-vector (zero off
// the set). Partition-independent (owned-only) and globally reduced. Used by the
// pump through-flow diagnostic to measure Q_out against the known Q_in. A
// positive value means net OUTFLOW through the set.
template<typename KeyType, typename RealType, typename ElementTag = HexTag>
inline RealType fluxThroughOwned(NSStepper<KeyType, RealType, ElementTag>& s,
                                 const cstone::DeviceVector<RealType>& du,
                                 const cstone::DeviceVector<RealType>& dv,
                                 const cstone::DeviceVector<RealType>& dw,
                                 const cstone::DeviceVector<RealType>& aX,
                                 const cstone::DeviceVector<RealType>& aY,
                                 const cstone::DeviceVector<RealType>& aZ)
{
    const auto& d_own = s.domain.getNodeOwnershipMap();
    size_t n = s.nodeCount;
    RealType local = RealType(0);
    if (aX.size() == n && aY.size() == n && aZ.size() == n)
    {
        local = mars::transformReduce(thrust::counting_iterator<size_t>(0),
            thrust::counting_iterator<size_t>(n),
            [own = d_own.data(), n2d = s.d_node_to_dof.data(), nOwn = s.numOwnedDofs,
             u = du.data(), v = dv.data(), w = dw.data(),
             ax = aX.data(), ay = aY.data(), az = aZ.data()] __device__ (size_t i) -> RealType {
                if (own[i] != 1) return RealType(0);
                int dof = n2d[i];
                if (dof < 0 || dof >= nOwn) return RealType(0);
                return u[i]*ax[i] + v[i]*ay[i] + w[i]*az[i];
            }, RealType(0), thrust::plus<RealType>());
    }
    RealType global = 0;
    MPI_Datatype mpi_r = std::is_same<RealType, double>::value ? MPI_DOUBLE : MPI_FLOAT;
    MPI_Allreduce(&local, &global, 1, mpi_r, MPI_SUM, MPI_COMM_WORLD);
    return global;
}

// One-pass area moment over this rank's OWNED outlet nodes: (sum A*p, sum A). Own POD rather than
// double2 so the header still compiles in the host-only test translation units.
struct AreaMoment { double aw; double a; };
struct AreaMomentPlus
{
    __host__ __device__ AreaMoment operator()(const AreaMoment& x, const AreaMoment& y) const
    {
        AreaMoment r; r.aw = x.aw + y.aw; r.a = x.a + y.a; return r;
    }
};
template<typename RealType>
struct OutletMomentFunctor
{
    const uint8_t*  own;
    const int*      n2d;
    int             nOwn;
    const RealType* p;
    const RealType* aScalar;                    // sum_f |A_f|/3, NOT the norm of the summed vector
    __device__ AreaMoment operator()(size_t i) const
    {
        AreaMoment r; r.aw = 0.0; r.a = 0.0;
        if (own[i] != 1) return r;
        const int dof = n2d[i];
        if (dof < 0 || dof >= nOwn) return r;   // owned only -> partition invariant
        const double A = double(aScalar[i]);
        if (A <= 0.0) return r;                 // zero off the outlet
        r.aw = A * double(p[i]);
        r.a  = A;
        return r;
    }
};

// Evaluated on ALL nodes, halo included: the boundary flux reads the trace at whichever node a
// facet touches, and a facet's corners can be halo nodes. Requires d_p halo-complete, which it is
// after the corrector's exchange.
// The map itself, in one place so the kernel and any host check share a definition rather than
// two that can drift.
template<typename RealType>
__host__ __device__ inline RealType outletTraceValue(RealType p, RealType meanP,
                                                     RealType pRef, RealType beta)
{
    return pRef + (RealType(1) - beta) * (p - meanP);
}

template<typename RealType>
__global__ void buildOutletPressureTraceKernel(const RealType* p,
                                               const RealType* aScalar,
                                               RealType pRef, RealType beta, RealType meanP,
                                               RealType* trace, size_t nodeCount)
{
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= nodeCount) return;
    trace[i] = RealType(0);
    // Scalar area, not the vector norm: a node whose facet normals cancel has real area and must
    // still carry a trace.
    if (aScalar[i] <= RealType(0)) return;
    trace[i] = outletTraceValue<RealType>(p[i], meanP, pRef, beta);
}

// Boundary term of the nodal pressure gradient at an average-pressure outlet.
//
// With B = B_i + B_o the gradient is g = M^-1(-B^T p + Z t), which under the nodal SCS boundary
// quadrature (each outlet triangle giving its three vertices A_f/3) reduces to
//
//     g_i = (G_0 p)_i + (t_i - p_i) * a_o,i / V_i,     a_o,i = sum_{f in i} A_f/3
//
// FREEZING THE TRACE DOES NOT REMOVE THIS. For an increment phi with delta t = 0 it still leaves
//
//     (G_v phi)_i = (G_0 phi)_i - phi_i * a_o,i / V_i
//
// which is the increment form: pass trace = nullptr. Setting phi = 0 on outlet volume nodes would
// drop the term instead of evaluating it, and that is a different (wrong) boundary condition.
//
// Q, the velocity-correction mask, is applied here: on a velocity-Dirichlet node the gradient does
// not move velocity, so the boundary term must not be added there either.
template<typename RealType>
__global__ void addOutletGradientTermKernel(const RealType* p, const RealType* trace,
                                            const RealType* aox, const RealType* aoy,
                                            const RealType* aoz,
                                            const RealType* massNode,
                                            const int* nodeToDof, const uint8_t* own,
                                            const uint8_t* isVelBcDof, int numOwnedDofs,
                                            RealType* gx, RealType* gy, RealType* gz,
                                            size_t nodeCount)
{
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= nodeCount) return;
    if (own[i] != 1) return;
    const int dof = nodeToDof[i];
    if (dof < 0 || dof >= numOwnedDofs) return;
    if (isVelBcDof != nullptr && isVelBcDof[dof]) return;      // Q = 0
    const RealType V = massNode[i];
    if (V <= RealType(0)) return;
    const RealType t = (trace != nullptr) ? trace[i] : RealType(0);
    const RealType c = (t - p[i]) / V;
    gx[i] += c * aox[i];
    gy[i] += c * aoy[i];
    gz[i] += c * aoz[i];
}

// Add it to a nodal gradient already normalized and sign-corrected. `trace` null -> increment form.
// Owned nodes only, so the caller must halo-publish afterwards if ghosts read the gradient.
template<typename KeyType, typename RealType, typename ElementTag>
inline void addOutletGradientTerm(NSStepper<KeyType, RealType, ElementTag>& s,
                                  const cstone::DeviceVector<RealType>& d_field,
                                  const RealType* trace,
                                  cstone::DeviceVector<RealType>& gx,
                                  cstone::DeviceVector<RealType>& gy,
                                  cstone::DeviceVector<RealType>& gz)
{
    if (s.outletBeta < RealType(0)) return;                     // default path untouched
    if (s.d_outletAreaVecX.size() != s.nodeCount) return;
    const int nB = int((s.nodeCount + s.blockSize - 1) / s.blockSize);
    if (nB == 0) return;
    addOutletGradientTermKernel<RealType><<<nB, s.blockSize>>>(
        d_field.data(), trace,
        s.d_outletAreaVecX.data(), s.d_outletAreaVecY.data(), s.d_outletAreaVecZ.data(),
        s.d_massNode.data(), s.d_node_to_dof.data(), s.ownershipMap().data(),
        (s.d_isBdryDof.size() == size_t(s.numOwnedDofs) ? s.d_isBdryDof.data() : nullptr),
        s.numOwnedDofs, gx.data(), gy.data(), gz.data(), s.nodeCount);
    const cudaError_t error = cudaGetLastError();
    if (error != cudaSuccess)
    {
        std::cerr << "ERROR: outlet boundary gradient: " << cudaGetErrorString(error) << '\n';
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
}

// Find, for every opening facet, the element behind it and that element's opposing node.
// One thread per element, binary search over the facets' sorted node triples. The facets are a
// SURFACE, so the search set is small and this is far cheaper than standing up a whole-mesh face
// topology for a diagnostic. Halo elements are searched on purpose: a facet belongs to the rank
// that owns its first node, and the tet behind it can be a halo element there.
// A boundary facet has exactly one adjacent element, so no two threads write the same slot.
template<typename KeyType>
__global__ void resolveOpeningFacetElementsKernel(
    const KeyType* c0, const KeyType* c1, const KeyType* c2, const KeyType* c3,
    const int* sortedTri,   // [nFacets*3], each row ascending, rows lexicographically sorted
    const int* triPerm,     // sorted row -> original facet index
    int nFacets,
    int* facetElem, int* facetOpp,
    size_t elementCount)
{
    size_t e = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (e >= elementCount || nFacets == 0) return;

    const int n[4] = {int(c0[e]), int(c1[e]), int(c2[e]), int(c3[e])};
    const int faceIdx[4][3] = {{0, 1, 2}, {0, 1, 3}, {0, 2, 3}, {1, 2, 3}};
    const int oppIdx[4]     = {3, 2, 1, 0};

    for (int f = 0; f < 4; ++f)
    {
        int a = n[faceIdx[f][0]], b = n[faceIdx[f][1]], c = n[faceIdx[f][2]];
        if (a > b) { int t = a; a = b; b = t; }
        if (b > c) { int t = b; b = c; c = t; }
        if (a > b) { int t = a; a = b; b = t; }

        int lo = 0, hi = nFacets - 1, hit = -1;
        while (lo <= hi)
        {
            const int  mid = (lo + hi) >> 1;
            const int* r   = sortedTri + 3 * mid;
            if (r[0] == a && r[1] == b && r[2] == c) { hit = mid; break; }
            const bool less = (r[0] < a) || (r[0] == a && (r[1] < b || (r[1] == b && r[2] < c)));
            if (less) lo = mid + 1; else hi = mid - 1;
        }
        if (hit >= 0)
        {
            const int orig  = triPerm[hit];
            facetElem[orig] = int(e);
            facetOpp[orig]  = n[oppIdx[f]];
        }
    }
}

// ONE evaluation of an opening facet's sample fluxes, shared by the continuity scatter and the
// reporting reduction so the two can never drift -- the review's requirement that diagnostics read
// the same boundary flux the operator uses.
//
// Nodal lumped triangle quadrature (spec section 1): triangle f=(a,b,c) gives three samples, one
// per vertex, each with vector area A_f/3, and a sample scatters to its OWN vertex control volume.
//
//   q_{f,r} = u_r.(A_f/3) + D_f (Gb_f - grad p_mix).(A_f/3)
//   grad p_mix = p_o grad N_o + sum_r t_r grad N_r      (face nodes carry the PRESCRIBED trace)
//   D_f        = mean of the three FACE-node coefficients, no opposing node
//
// The advective parts sum to mean(u).A_f exactly, so the triangle total is unchanged by splitting.
// The stabilization part carries no r dependence, so it divides equally over the three samples.
// Returns false if the facet has an unresolved vertex.
template<typename KeyType, typename RealType>
__device__ inline bool outletFacetSampleFlux(
    int f,
    const KeyType* c0, const KeyType* c1, const KeyType* c2, const KeyType* c3,
    const int* triNode, const int* triElem, const int* triOpp, const uint8_t* triIsOutlet,
    const RealType* aX, const RealType* aY, const RealType* aZ,
    const RealType* u, const RealType* v, const RealType* w,
    const RealType* p, const RealType* Gx, const RealType* Gy, const RealType* Gz,
    const RealType* nodeX, const RealType* nodeY, const RealType* nodeZ,
    const RealType* tauNode, RealType tau,
    const RealType* pTrace, RealType pBc, bool keepSmooth,
    int nodeOut[3], RealType q[3])
{
    const int f0 = triNode[3 * f], f1 = triNode[3 * f + 1], f2 = triNode[3 * f + 2];
    if (f0 < 0 || f1 < 0 || f2 < 0) return false;
    nodeOut[0] = f0; nodeOut[1] = f1; nodeOut[2] = f2;

    const RealType third = RealType(1) / RealType(3);
    const RealType Ax = aX[f], Ay = aY[f], Az = aZ[f];
    const RealType Ax3 = Ax * third, Ay3 = Ay * third, Az3 = Az * third;

    // Each sample carries its OWN vertex velocity against A_f/3.
    q[0] = u[f0] * Ax3 + v[f0] * Ay3 + w[f0] * Az3;
    q[1] = u[f1] * Ax3 + v[f1] * Ay3 + w[f1] * Az3;
    q[2] = u[f2] * Ax3 + v[f2] * Ay3 + w[f2] * Az3;

    const int e   = triElem[f];
    const int opp = triOpp[f];
    if (triIsOutlet[f] && e >= 0 && opp >= 0 && p != nullptr)
    {
        const KeyType* cc[4] = {c0, c1, c2, c3};
        RealType coords[4][3], projected_gradient[4][3];
        int en[4], face_nodes[3] = {-1, -1, -1}, opposite = -1;
        for (int i = 0; i < 4; ++i)
        {
            en[i]        = int(cc[i][e]);
            coords[i][0] = nodeX[en[i]];
            coords[i][1] = nodeY[en[i]];
            coords[i][2] = nodeZ[en[i]];
            projected_gradient[i][0] = keepSmooth ? Gx[en[i]] : RealType(0);
            projected_gradient[i][1] = keepSmooth ? Gy[en[i]] : RealType(0);
            projected_gradient[i][2] = keepSmooth ? Gz[en[i]] : RealType(0);
            if (en[i] == opp) opposite = i;
            for (int r = 0; r < 3; ++r)
                if (en[i] == nodeOut[r]) face_nodes[r] = i;
        }
        if (opposite < 0 || face_nodes[0] < 0 || face_nodes[1] < 0 || face_nodes[2] < 0) return false;
        RealType velocity[3][3], trace[3], coefficient[3];
        for (int r = 0; r < 3; ++r)
        {
            const int n = nodeOut[r];
            velocity[r][0] = u[n]; velocity[r][1] = v[n]; velocity[r][2] = w[n];
            trace[r] = pTrace ? pTrace[n] : pBc;
            coefficient[r] = tauNode ? tauNode[n] : tau;
        }
        const RealType area[3] = {Ax, Ay, Az};
        outlet_facet_sample_flux(coords, face_nodes, opposite, area, velocity, p[opp], trace,
                                 projected_gradient, coefficient, q);
    }
    return true;
}

// Each unique opening sample scatters to its own vertex, before the single reverse-add.
// The inlet carries its prescribed velocity directly; no separate opening source is added.
template<typename KeyType, typename RealType>
__global__ void scatterOutletContinuityKernel(
    const KeyType* c0, const KeyType* c1, const KeyType* c2, const KeyType* c3,
    const int* triNode, const int* triElem, const int* triOpp, const uint8_t* triIsOutlet,
    const RealType* aX, const RealType* aY, const RealType* aZ,
    const RealType* u, const RealType* v, const RealType* w,
    const RealType* p, const RealType* Gx, const RealType* Gy, const RealType* Gz,
    const RealType* nodeX, const RealType* nodeY, const RealType* nodeZ,
    const RealType* tauNode, RealType tau,
    const RealType* pTrace, RealType pBc, bool keepSmooth,
    RealType* divAccNode, int nFacets)
{
    const int f = blockIdx.x * blockDim.x + threadIdx.x;
    if (f >= nFacets) return;
    int      nodes[3];
    RealType q[3];
    if (!outletFacetSampleFlux<KeyType, RealType>(
            f, c0, c1, c2, c3, triNode, triElem, triOpp, triIsOutlet,
            aX, aY, aZ, u, v, w, p, Gx, Gy, Gz, nodeX, nodeY, nodeZ,
            tauNode, tau, pTrace, pBc, keepSmooth, nodes, q))
        return;
    for (int r = 0; r < 3; ++r) atomicAdd(&divAccNode[nodes[r]], q[r]);
}

// Validate once before the frozen-state correction loop, with every rank participating.
template<typename KeyType, typename RealType, typename ElementTag>
inline void validate_outlet_continuity(NSStepper<KeyType, RealType, ElementTag>& s)
{
    if constexpr (std::is_same_v<ElementTag, TetTag>)
    {
        const size_t n = s.nodeCount;
        const size_t facets = s.d_openingTriAreaX.size();
        const size_t elements = s.domain.getElementCount();
        const auto& ctx = s.vmsCtx;
        int invalid = !ctx.valid || !std::isfinite(ctx.dtEff) || !(ctx.dtEff > RealType(0))
            || s.relaxMass != RealType(1)
            || ctx.Gx.size() != n || ctx.Gy.size() != n || ctx.Gz.size() != n
            || (!ctx.tauNode.empty() && ctx.tauNode.size() != n)
            || (ctx.tauNode.empty() && (!std::isfinite(ctx.tauScalar) || !(ctx.tauScalar > RealType(0))))
            || s.d_p.size() != n || s.d_pTraceOutlet.size() != n
            || s.domain.getNodeX().size() != n || s.domain.getNodeY().size() != n
            || s.domain.getNodeZ().size() != n || s.elementCount != elements
            || s.d_areaVec_x.size() != 6 * elements || s.d_areaVec_y.size() != 6 * elements
            || s.d_areaVec_z.size() != 6 * elements || s.d_isBdryNode.size() != n
            || s.d_openingTriNode.size() != 3 * facets || s.d_openingTriElem.size() != facets
            || s.d_openingTriOpp.size() != facets || s.d_openingTriIsOutlet.size() != facets
            || s.d_openingTriAreaY.size() != facets || s.d_openingTriAreaZ.size() != facets;
        if (!invalid && elements > 0)
        {
            const auto cp = connPtrs<ElementTag, KeyType>(s.domain.getElementToNodeConnectivity());
            const KeyType *c0 = cp[0], *c1 = cp[1], *c2 = cp[2], *c3 = cp[3];
            const RealType *x = s.domain.getNodeX().data(), *y = s.domain.getNodeY().data();
            const RealType* z = s.domain.getNodeZ().data();
            const RealType* coefficient = ctx.tauNode.empty() ? nullptr : ctx.tauNode.data();
            // Apre consumes halo elements too. Reject a tet that its positive-Jacobian assembly
            // would skip, and validate coefficients at every vertex that either operator reads.
            invalid = mars::transformReduce(thrust::counting_iterator<size_t>(0), thrust::counting_iterator<size_t>(elements),
                [=] __device__(size_t e) -> int {
                    const KeyType* cc[4] = {c0, c1, c2, c3};
                    RealType coords[4][3];
                    for (int i = 0; i < 4; ++i)
                    {
                        const size_t node = size_t(cc[i][e]);
                        if (node >= n) return 1;
                        if (coefficient && (!isfinite(coefficient[node]) || !(coefficient[node] > RealType(0))))
                            return 1;
                        coords[i][0] = x[node]; coords[i][1] = y[node]; coords[i][2] = z[node];
                    }
                    RealType det, gradient[4][3];
                    outlet_tet_gradient(coords, det, gradient);
                    if (!isfinite(det) || !(det > RealType(0))) return 1;
                    for (int i = 0; i < 4; ++i)
                        for (int j = 0; j < 3; ++j) if (!isfinite(gradient[i][j])) return 1;
                    return 0;
                }, 0, thrust::maximum<int>());
        }
        if (!invalid && facets > 0)
        {
            const auto& conn = s.domain.getElementToNodeConnectivity();
            const auto cp = connPtrs<ElementTag, KeyType>(conn);
            const KeyType *c0 = cp[0], *c1 = cp[1], *c2 = cp[2], *c3 = cp[3];
            const int *tri = s.d_openingTriNode.data(), *elem = s.d_openingTriElem.data();
            const int* opp = s.d_openingTriOpp.data();
            const RealType *ax = s.d_openingTriAreaX.data(), *ay = s.d_openingTriAreaY.data();
            const RealType *az = s.d_openingTriAreaZ.data();
            const RealType *x = s.domain.getNodeX().data(), *y = s.domain.getNodeY().data();
            const RealType* z = s.domain.getNodeZ().data();
            invalid = mars::transformReduce(thrust::counting_iterator<size_t>(0), thrust::counting_iterator<size_t>(facets),
                [=] __device__(size_t f) -> int {
                    const int e = elem[f], o = opp[f];
                    if (e < 0 || size_t(e) >= elements || o < 0 || size_t(o) >= n) return 1;
                    const int face[3] = {tri[3*f], tri[3*f+1], tri[3*f+2]};
                    for (int r = 0; r < 3; ++r)
                        if (face[r] < 0 || size_t(face[r]) >= n || face[r] == o) return 1;
                    if (face[0] == face[1] || face[1] == face[2] || face[0] == face[2]) return 1;
                    const KeyType* cc[4] = {c0, c1, c2, c3};
                    RealType coords[4][3];
                    int opposite = -1, found = 0;
                    for (int i = 0; i < 4; ++i)
                    {
                        const size_t node = size_t(cc[i][e]);
                        if (node >= n) return 1;
                        if (node == size_t(o)) opposite = i;
                        for (int r = 0; r < 3; ++r) if (node == size_t(face[r])) ++found;
                        coords[i][0] = x[node]; coords[i][1] = y[node]; coords[i][2] = z[node];
                    }
                    if (opposite < 0 || found != 3) return 1;
                    RealType det, gradient[4][3];
                    outlet_tet_gradient(coords, det, gradient);
                    if (!isfinite(det) || !(det > RealType(0))) return 1;
                    const RealType outward = ax[f] * gradient[opposite][0]
                                           + ay[f] * gradient[opposite][1]
                                           + az[f] * gradient[opposite][2];
                    return isfinite(outward) && outward < RealType(0) ? 0 : 1;
                }, 0, thrust::maximum<int>());
        }
        int any_invalid = 0;
        MPI_Allreduce(&invalid, &any_invalid, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
        if (any_invalid)
        {
            if (s.rank == 0) std::cerr << "ERROR: invalid frozen outlet coefficient, context, or tetrahedral geometry\n";
            MPI_Abort(MPI_COMM_WORLD, 1);
        }
    }
}

// Integrated volume flux R = C{F_u u + T(W Gbar - L_v p - L_t trace)}.
// Inputs and frozen context are halo-complete. No row masks, history writes, or source patches.
template<typename KeyType, typename RealType, typename ElementTag>
inline void assemble_outlet_continuity_fields(NSStepper<KeyType, RealType, ElementTag>& s,
                                     const RealType* u, const RealType* v, const RealType* w,
                                     const RealType* pressure, const RealType* trace,
                                     RealType p_ref, bool keep_smooth,
                                     cstone::DeviceVector<RealType>& residual)
{
    if constexpr (std::is_same_v<ElementTag, TetTag>)
    {
        residual.resize(s.nodeCount);
        if (s.nodeCount > 0)
        {
            auto begin = thrust::device_pointer_cast(residual.data());
            thrust::fill(thrust::device, begin, begin + s.nodeCount, RealType(0));
        }
        const auto& conn = s.domain.getElementToNodeConnectivity();
        const auto cp = connPtrs<ElementTag, KeyType>(conn);
        const auto& ctx = s.vmsCtx;
        const auto& x = s.domain.getNodeX();
        const auto& y = s.domain.getNodeY();
        const auto& z = s.domain.getNodeZ();
        const RealType* tau_node = ctx.tauNode.size() == s.nodeCount ? ctx.tauNode.data() : nullptr;
        const size_t num_local = s.domain.localElementCount();
        const int n_facets = int(s.d_openingTriAreaX.size());
        auto check_launch = [](cudaError_t error) {
            if (error != cudaSuccess)
            {
                std::cerr << "ERROR: outlet continuity: " << cudaGetErrorString(error) << "\n";
                MPI_Abort(MPI_COMM_WORLD, 1);
            }
        };
        if (num_local > 0)
        {
            const int blocks = int((num_local + s.blockSize - 1) / s.blockSize);
            computeDivergenceVMSTetKernel<KeyType, RealType><<<blocks, s.blockSize>>>(
                cp[0], cp[1], cp[2], cp[3], u, v, w, pressure,
                ctx.Gx.data(), ctx.Gy.data(), ctx.Gz.data(), x.data(), y.data(), z.data(),
                s.d_areaVec_x.data(), s.d_areaVec_y.data(), s.d_areaVec_z.data(),
                ctx.tauScalar, tau_node, keep_smooth, RealType(1), nullptr,
                s.d_isBdryNode.size() == s.nodeCount ? s.d_isBdryNode.data() : nullptr,
                residual.data(), s.domain.startIndex(), num_local);
            check_launch(cudaGetLastError());
        }
        if (n_facets > 0)
        {
            const int blocks = (n_facets + s.blockSize - 1) / s.blockSize;
            scatterOutletContinuityKernel<KeyType, RealType><<<blocks, s.blockSize>>>(
                cp[0], cp[1], cp[2], cp[3], s.d_openingTriNode.data(),
                s.d_openingTriElem.data(), s.d_openingTriOpp.data(), s.d_openingTriIsOutlet.data(),
                s.d_openingTriAreaX.data(), s.d_openingTriAreaY.data(), s.d_openingTriAreaZ.data(),
                u, v, w, pressure, ctx.Gx.data(), ctx.Gy.data(), ctx.Gz.data(),
                x.data(), y.data(), z.data(), tau_node, ctx.tauScalar,
                trace, p_ref, keep_smooth, residual.data(), n_facets);
            check_launch(cudaGetLastError());
        }
        s.domain.reverseExchangeNodeHaloAdd(residual);
    }
}

template<typename KeyType, typename RealType, typename ElementTag>
inline void assemble_outlet_continuity(NSStepper<KeyType, RealType, ElementTag>& s,
                                      const RealType* u, const RealType* v, const RealType* w,
                                      cstone::DeviceVector<RealType>& residual)
{
    assemble_outlet_continuity_fields(s, u, v, w, s.d_p.data(), s.d_pTraceOutlet.data(),
                                      s.outletPRef, s.vmsCtx.keepSmooth, residual);
}

// Boundary mass flux per opening facet, matching OpenAccel's boundary mDot:
//   pressure outlet (flowModel.cpp:8418):  mdot = u_f.A + tau_b*((G_b - grad p|_b).A)
//   velocity inlet  (flowModel.cpp:7181):  mdot = u_f.A            -- no stabilization, by design
//
// The prescribed outlet pressure enters through the GRADIENT's node vector, not as a
// (p_bip - p_spec) difference: the adjacent tet's face-node pressures are replaced by the
// boundary value and grad p is taken of that mixed vector (their flowModel.cpp:8292).
//
// ADAPTATION, stated plainly rather than hidden: OpenAccel carries several integration points per
// face and blends the projected gradient at each against the single face node nearest it
// (faceIpNodeMap / opposingNodes, :8354-8372). We lump one value per triangle, so the face side of
// that two-point mean is the 3-node average. Same arithmetic blend, coarser quadrature.
//
// Volume flux, not mass flux: MARS is volume-based throughout, so rho is absent. It cancels in the
// imbalance ratio at constant density -- but never print this next to one of their absolute numbers.
template<typename KeyType, typename RealType>
__global__ void boundaryMassFluxKernel(
    const KeyType* c0, const KeyType* c1, const KeyType* c2, const KeyType* c3,
    const int* triNode, const int* triElem, const int* triOpp, const uint8_t* triIsOutlet,
    const RealType* aX, const RealType* aY, const RealType* aZ,
    const RealType* u, const RealType* v, const RealType* w,
    const RealType* p, const RealType* Gx, const RealType* Gy, const RealType* Gz,
    const RealType* nodeX, const RealType* nodeY, const RealType* nodeZ,
    const RealType* tauNode, RealType tau,
    // Prescribed outlet pressure: the per-node trace when present, else the scalar fallback.
    const RealType* pTrace, RealType pBc, bool keepSmooth,
    double* partialIn, double* partialOut, int nFacets)
{
    const int f = blockIdx.x * blockDim.x + threadIdx.x;
    double mIn = 0.0, mOut = 0.0;

    if (f < nFacets)
    {
        int nodes[3];
        RealType samples[3];
        if (outletFacetSampleFlux<KeyType, RealType>(
                f, c0, c1, c2, c3, triNode, triElem, triOpp, triIsOutlet,
                aX, aY, aZ, u, v, w, p, Gx, Gy, Gz, nodeX, nodeY, nodeZ,
                tauNode, tau, pTrace, pBc, keepSmooth, nodes, samples))
        {
            const RealType flux = samples[0] + samples[1] + samples[2];
            if (flux < RealType(0)) mIn = double(flux); else mOut = double(flux);
        }
    }

    __shared__ double sIn[256];
    __shared__ double sOut[256];
    const int t = threadIdx.x;
    sIn[t] = mIn; sOut[t] = mOut;
    __syncthreads();
    for (int s2 = blockDim.x / 2; s2 > 0; s2 >>= 1)
    {
        if (t < s2) { sIn[t] += sIn[t + s2]; sOut[t] += sOut[t + s2]; }
        __syncthreads();
    }
    if (t == 0) { partialIn[blockIdx.x] = sIn[0]; partialOut[blockIdx.x] = sOut[0]; }
}

// Refresh the outlet pressure trace from the current pressure field. LAGGED on purpose: called
// once per timestep before the predictor, so the trace is frozen for the whole step and the inner
// pressure Jacobian sees delta p_trace = 0. That is NOT the same as phi = 0 on outlet volume nodes.
// Collective -- every rank must call it, including ranks owning no outlet nodes.
template<typename KeyType, typename RealType, typename ElementTag>
inline void updateOutletPressureTrace(NSStepper<KeyType, RealType, ElementTag>& s)
{
    if (s.outletBeta < RealType(0)) return;                    // disabled -> classic p=0 outlet
    int invalid = s.d_outletAreaScalar.size() != s.nodeCount || s.d_p.size() != s.nodeCount;
    int any_invalid = 0;
    MPI_Allreduce(&invalid, &any_invalid, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if (any_invalid)
    {
        if (s.rank == 0) std::cerr << "ERROR: invalid outlet trace storage\n";
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    if (s.d_pTraceOutlet.size() != s.nodeCount) s.d_pTraceOutlet.resize(s.nodeCount);

    OutletMomentFunctor<RealType> f{s.domain.getNodeOwnershipMap().data(),
                                    s.d_node_to_dof.data(), s.numOwnedDofs,
                                    s.d_p.data(), s.d_outletAreaScalar.data()};
    AreaMoment zero{0.0, 0.0};
    AreaMoment loc = mars::transformReduce(thrust::counting_iterator<size_t>(0),
                                              thrust::counting_iterator<size_t>(s.nodeCount),
                                              f, zero, AreaMomentPlus());
    double both[2] = {loc.aw, loc.a}, sum[2] = {0.0, 0.0};
    MPI_Allreduce(both, sum, 2, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

    // Empty or zero-area patch: fall back to the prescribed level. Never divide by zero.
    const RealType meanP  = (sum[1] > 0.0) ? RealType(sum[0] / sum[1]) : s.outletPRef;
    s.lastOutletTraceMean = meanP;
    s.lastOutletArea      = RealType(sum[1]);

    const int nB = int((s.nodeCount + s.blockSize - 1) / s.blockSize);
    if (nB > 0)
    {
        buildOutletPressureTraceKernel<RealType><<<nB, s.blockSize>>>(
            s.d_p.data(), s.d_outletAreaScalar.data(),
            s.outletPRef, s.outletBeta, meanP, s.d_pTraceOutlet.data(), s.nodeCount);
        const cudaError_t error = cudaGetLastError();
        if (error != cudaSuccess)
        {
            std::cerr << "ERROR: outlet pressure trace: " << cudaGetErrorString(error) << "\n";
            MPI_Abort(MPI_COMM_WORLD, 1);
        }
    }
    s.domain.exchangeNodeHalo(s.d_pTraceOutlet);
}

// Facets with no adjacent element found. Device reduction on purpose: the alternative is a full
// D2H of the per-facet element indices, which the host never otherwise needs.
// NOT collective -- the caller must reduce, on EVERY rank, including ranks owning no facets.
template<typename KeyType, typename RealType, typename ElementTag>
inline long long unresolvedOpeningFacets(const NSStepper<KeyType, RealType, ElementTag>& s)
{
    const size_t n = s.d_openingTriElem.size();
    if (n == 0) return 0;
    auto p = thrust::device_pointer_cast(s.d_openingTriElem.data());
    return (long long)mars::countIf(p, p + n,
                                       [] __device__(int e) -> bool { return e < 0; });
}

// Net in/out flux through every opening, in OpenAccel's convention (flowModel.cpp:2696-2713,
// :3062-3094): `in` sums the NEGATIVE (inflowing) facet fluxes and `out` the positive ones, so
// the percentage they report is
//     imbalance = (in + out) / in * 100        with in < 0
// Positive means less leaves than enters. This replaces the old Q_out/Q_in ratio, which divided a
// discrete outlet sum by an ANALYTIC inlet number and measured the raw nodal velocity on top.
// Collective -- every rank must call it.
template<typename KeyType, typename RealType, typename ElementTag>
inline void boundaryMassBalance(NSStepper<KeyType, RealType, ElementTag>& s,
                                const VmsFluxCtx<RealType>* rc, double& qIn, double& qOut)
{
    qIn = 0.0; qOut = 0.0;
    if constexpr (!std::is_same_v<ElementTag, TetTag>) { return; }
    else
    {
        const int nFacets = int(s.d_openingTriAreaX.size());
        double locIn = 0.0, locOut = 0.0;
        if (nFacets > 0 && s.d_openingTriElem.size() == size_t(nFacets))
        {
            const auto& d_conn = s.domain.getElementToNodeConnectivity();
            auto       cp  = connPtrs<ElementTag, KeyType>(d_conn);
            const int  blk = 256;
            const int  nB  = (nFacets + blk - 1) / blk;
            s.d_outlet_flux_in.resize(nB);
            s.d_outlet_flux_out.resize(nB);
            const bool haveRc = (rc && rc->valid);
            boundaryMassFluxKernel<KeyType, RealType><<<nB, blk>>>(
                cp[0], cp[1], cp[2], cp[3],
                s.d_openingTriNode.data(), s.d_openingTriElem.data(),
                s.d_openingTriOpp.data(), s.d_openingTriIsOutlet.data(),
                s.d_openingTriAreaX.data(), s.d_openingTriAreaY.data(), s.d_openingTriAreaZ.data(),
                s.d_u.data(), s.d_v.data(), s.d_w.data(),
                haveRc ? s.d_p.data()  : nullptr,
                haveRc ? rc->Gx.data() : nullptr,
                haveRc ? rc->Gy.data() : nullptr,
                haveRc ? rc->Gz.data() : nullptr,
                s.domain.getNodeX().data(), s.domain.getNodeY().data(), s.domain.getNodeZ().data(),
                (haveRc && rc->tauNode.size() == s.nodeCount) ? rc->tauNode.data() : nullptr,
                haveRc ? rc->tauScalar : RealType(0),
                // The trace when the average-pressure outlet is on; otherwise --outlet=do-nothing
                // pins the whole face to p=0 and the scalar fallback is exactly that.
                (s.d_pTraceOutlet.size() == s.nodeCount) ? s.d_pTraceOutlet.data() : nullptr,
                s.outletBeta >= RealType(0) ? s.outletPRef : RealType(0),
                haveRc ? rc->keepSmooth : true,
                s.d_outlet_flux_in.data(), s.d_outlet_flux_out.data(), nFacets);
            const cudaError_t error = cudaGetLastError();
            if (error != cudaSuccess)
            {
                std::cerr << "ERROR: outlet flux reduction: " << cudaGetErrorString(error) << "\n";
                MPI_Abort(MPI_COMM_WORLD, 1);
            }
            auto pi = thrust::device_pointer_cast(s.d_outlet_flux_in.data());
            auto po = thrust::device_pointer_cast(s.d_outlet_flux_out.data());
            locIn  = mars::reduce(pi, pi + nB, 0.0, thrust::plus<double>());
            locOut = mars::reduce(po, po + nB, 0.0, thrust::plus<double>());
        }
        double both[2] = {locIn, locOut}, sum[2] = {0.0, 0.0};
        MPI_Allreduce(both, sum, 2, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
        qIn = sum[0]; qOut = sum[1];
    }
}

// Flux out of the graph subset whose node coordinate is <= cut. Internal SCS contributions
// cancel when both endpoints lie in the subset. A crossing contributes +q if L is inside,
// -q if R is inside. This is a control-volume cut, not geometric plane-intersection quadrature.
template<typename KeyType, typename RealType, typename ElementTag>
__global__ void interiorCutFluxKernel(const KeyType* c0, const KeyType* c1,
                                      const KeyType* c2, const KeyType* c3,
                                      const KeyType* c4, const KeyType* c5,
                                      const KeyType* c6, const KeyType* c7,
                                      const RealType* vx, const RealType* vy, const RealType* vz,
                                      const RealType* nodeAxis,   // node coord along the cut axis
                                      const RealType* areaVecX,
                                      const RealType* areaVecY,
                                      const RealType* areaVecZ,
                                      // Rhie-Chow: pass p != nullptr to probe the STABILIZED face
                                      // flux instead of the raw interpolated one. Under RC the
                                      // stabilized flux is the conserved quantity and the nodal
                                      // velocity is not, so a raw probe reads -S, not transport.
                                      const RealType* p,
                                      const RealType* gradPx, const RealType* gradPy,
                                      const RealType* gradPz,
                                      const RealType* nodeX, const RealType* nodeY,
                                      const RealType* nodeZ,
                                      const RealType* tauNode,    // null -> the scalar tau
                                      RealType tau, bool keepSmooth,
                                      const uint8_t* isVelBc,
                                      RealType cut,
                                      double* partial,            // one slot per block
                                      size_t startElem, size_t numLocal)
{
    size_t k = blockIdx.x * blockDim.x + threadIdx.x;
    double mine = 0.0;
    if (k < numLocal)
    {
        size_t e = startElem + k;
        constexpr int NPE  = ElemTraits<ElementTag>::NodesPerElem;
        constexpr int NSCS = ElemTraits<ElementTag>::ScsPerElem;
        const KeyType* cc[8] = {c0, c1, c2, c3, c4, c5, c6, c7};
        KeyType n[NPE];
        for (int i = 0; i < NPE; ++i) n[i] = cc[i][e];

        // dN/dx is constant over a linear tet, so the element pressure gradient is the same for
        // all SCS -- compute it once instead of per ip.
        RealType dpdx = 0, dpdy = 0, dpdz = 0;
        if constexpr (std::is_same_v<ElementTag, TetTag>)
        {
            if (p != nullptr)
            {
                RealType coords[4][3];
                for (int i = 0; i < NPE; ++i)
                {
                    coords[i][0] = nodeX[n[i]];
                    coords[i][1] = nodeY[n[i]];
                    coords[i][2] = nodeZ[n[i]];
                }
                RealType det, dNdx[4][3];
                Tet4CVFEM::jacobian_and_dNdx<RealType>(coords, det, dNdx);
                for (int kk = 0; kk < NPE; ++kk)
                {
                    RealType pk = p[n[kk]];
                    dpdx += dNdx[kk][0] * pk;
                    dpdy += dNdx[kk][1] * pk;
                    dpdz += dNdx[kk][2] * pk;
                }
            }
        }

        for (int ip = 0; ip < NSCS; ++ip)
        {
            int nodeL, nodeR; scsLR<ElementTag>(ip, nodeL, nodeR);
            KeyType iL = n[nodeL];
            KeyType iR = n[nodeR];
            RealType aL = nodeAxis[iL];
            RealType aR = nodeAxis[iR];
            const int orientation = outlet_cut_weight(aL, aR, cut);
            if (orientation == 0) continue;
            RealType vfx = RealType(0.5) * (vx[iL] + vx[iR]);
            RealType vfy = RealType(0.5) * (vy[iL] + vy[iR]);
            RealType vfz = RealType(0.5) * (vz[iL] + vz[iR]);
            size_t off = e * NSCS + ip;
            RealType f = vfx * areaVecX[off] + vfy * areaVecY[off] + vfz * areaVecZ[off];
            if constexpr (std::is_same_v<ElementTag, TetTag>)
            {
                if (p != nullptr)
                {
                    // Term for term the same as computeDivergenceVMSTetKernel, including the
                    // velocity-Dirichlet endpoint weighting. The probe has to measure exactly the
                    // flux the pressure solve drives to zero, or it proves nothing.
                    const RealType wL =
                        (isVelBc != nullptr && isVelBc[iL]) ? RealType(0) : RealType(0.5);
                    const RealType wR =
                        (isVelBc != nullptr && isVelBc[iR]) ? RealType(0) : RealType(0.5);
                    RealType Gx = keepSmooth ? wL * gradPx[iL] + wR * gradPx[iR] : RealType(0);
                    RealType Gy = keepSmooth ? wL * gradPy[iL] + wR * gradPy[iR] : RealType(0);
                    RealType Gz = keepSmooth ? wL * gradPz[iL] + wR * gradPz[iR] : RealType(0);
                    RealType tauIp = tauNode ? RealType(0.5) * (tauNode[iL] + tauNode[iR]) : tau;
                    f += tauIp * ((Gx - dpdx) * areaVecX[off] + (Gy - dpdy) * areaVecY[off]
                                  + (Gz - dpdz) * areaVecZ[off]);
                }
            }
            mine += double(orientation) * double(f);
        }
    }
    // block reduce into shared then one atomic per block
    __shared__ double sdata[256];
    int t = threadIdx.x;
    sdata[t] = mine;
    __syncthreads();
    for (int s2 = blockDim.x / 2; s2 > 0; s2 >>= 1) {
        if (t < s2) sdata[t] += sdata[t + s2];
        __syncthreads();
    }
    if (t == 0) partial[blockIdx.x] = sdata[0];
}

// Host wrapper: signed interior flux across the plane (cut along the given axis,
// 0=x,1=y,2=z). Owned elements only; globally reduced. Reads s.d_u/v/w.
template<typename KeyType, typename RealType, typename ElementTag = HexTag>
inline RealType interiorCutFlux(NSStepper<KeyType, RealType, ElementTag>& s,
                                int axis, RealType cut,
                                const VmsFluxCtx<RealType>* rc = nullptr)
{
    const auto& d_conn = s.domain.getElementToNodeConnectivity();
    auto cp = connPtrs<ElementTag, KeyType>(d_conn);
    const KeyType* c0 = cp[0]; const KeyType* c1 = cp[1];
    const KeyType* c2 = cp[2]; const KeyType* c3 = cp[3];
    const KeyType* c4 = nullptr; const KeyType* c5 = nullptr;
    const KeyType* c6 = nullptr; const KeyType* c7 = nullptr;
    if constexpr (std::is_same_v<ElementTag, HexTag>) { c4 = cp[4]; c5 = cp[5]; c6 = cp[6]; c7 = cp[7]; }
    size_t startElem = s.domain.startIndex();
    size_t numLocal  = s.domain.localElementCount();
    int blk = 256;
    int eBlocks = numLocal > 0 ? int((numLocal + blk - 1) / blk) : 0;

    const RealType* nodeAxis = (axis == 0) ? s.domain.getNodeX().data()
                             : (axis == 1) ? s.domain.getNodeY().data()
                                           : s.domain.getNodeZ().data();
    double local = 0.0;
    if (eBlocks > 0)
    {
        s.d_cut_partial.resize(eBlocks);
        interiorCutFluxKernel<KeyType, RealType, ElementTag><<<eBlocks, blk>>>(
            c0, c1, c2, c3, c4, c5, c6, c7,
            s.d_u.data(), s.d_v.data(), s.d_w.data(),
            nodeAxis,
            s.d_areaVec_x.data(), s.d_areaVec_y.data(), s.d_areaVec_z.data(),
            (rc && rc->valid) ? s.d_p.data()  : nullptr,
            (rc && rc->valid) ? rc->Gx.data() : nullptr,
            (rc && rc->valid) ? rc->Gy.data() : nullptr,
            (rc && rc->valid) ? rc->Gz.data() : nullptr,
            s.domain.getNodeX().data(), s.domain.getNodeY().data(), s.domain.getNodeZ().data(),
            (rc && rc->valid && rc->tauNode.size() == s.nodeCount) ? rc->tauNode.data() : nullptr,
            (rc && rc->valid) ? rc->tauScalar : RealType(0),
            rc && rc->valid && rc->keepSmooth,
            (s.d_isBdryNode.size() == s.nodeCount ? s.d_isBdryNode.data() : nullptr),
            cut, s.d_cut_partial.data(), startElem, numLocal);
        const cudaError_t error = cudaGetLastError();
        if (error != cudaSuccess)
        {
            std::cerr << "ERROR: interior cut flux: " << cudaGetErrorString(error) << '\n';
            MPI_Abort(MPI_COMM_WORLD, 1);
        }
        auto pp = thrust::device_pointer_cast(s.d_cut_partial.data());
        local = mars::reduce(pp, pp + eBlocks, 0.0, thrust::plus<double>());
    }
    double global = 0.0;
    MPI_Allreduce(&local, &global, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    return RealType(global);
}

// Sum of an owned-node device vector (e.g. divergence accumulator). Used to
// check the consistency condition int(div u) = 0 for periodic NS.
template<typename KeyType, typename RealType, typename ElementTag = HexTag>
inline RealType sumOwned(NSStepper<KeyType, RealType, ElementTag>& s,
                         const cstone::DeviceVector<RealType>& v)
{
    const auto& d_own = s.domain.getNodeOwnershipMap();
    size_t n = s.nodeCount;
    RealType local = mars::transformReduce(thrust::counting_iterator<size_t>(0),
        thrust::counting_iterator<size_t>(n),
        [own = d_own.data(), n2d = s.d_node_to_dof.data(),
         nOwn = s.numOwnedDofs, vp = v.data()] __device__ (size_t i) -> RealType {
            if (own[i] != 1) return RealType(0);
            int dof = n2d[i];
            if (dof < 0 || dof >= nOwn) return RealType(0);
            return vp[i];
        }, RealType(0), thrust::plus<RealType>());
    RealType global = 0;
    MPI_Datatype mpi_r = std::is_same<RealType, double>::value ? MPI_DOUBLE : MPI_FLOAT;
    MPI_Allreduce(&local, &global, 1, mpi_r, MPI_SUM, MPI_COMM_WORLD);
    return global;
}

// Compute div(u, v, w) lumped per node, return (max_abs, RMS) over owned
// interior nodes. Used to inspect divergence of intermediate velocity fields.
template<typename KeyType, typename RealType, typename ElementTag = HexTag>
inline void divMaxAndRmsOwned(NSStepper<KeyType, RealType, ElementTag>& s,
                              const cstone::DeviceVector<RealType>& d_u,
                              const cstone::DeviceVector<RealType>& d_v,
                              const cstone::DeviceVector<RealType>& d_w,
                              RealType& outMax, RealType& outRms)
{
    const auto& d_own = s.domain.getNodeOwnershipMap();
    const auto& d_conn = s.domain.getElementToNodeConnectivity();
    // connPtrs gives NodesPerElem pointers; c4..c7 stay nullptr for tet (the
    // templated Phase-1 kernels read c0..c3 only when ElementTag==TetTag).
    auto cp = connPtrs<ElementTag, KeyType>(d_conn);
    const KeyType* c0 = cp[0]; const KeyType* c1 = cp[1];
    const KeyType* c2 = cp[2]; const KeyType* c3 = cp[3];
    const KeyType* c4 = nullptr; const KeyType* c5 = nullptr;
    const KeyType* c6 = nullptr; const KeyType* c7 = nullptr;
    if constexpr (std::is_same_v<ElementTag, HexTag>) { c4 = cp[4]; c5 = cp[5]; c6 = cp[6]; c7 = cp[7]; }
    // OWNED-only per-element scatter (proven-green pattern, commit 5da5d6a).
    // Looping owned+halo would double-count shared rank-boundary faces because
    // reverseExchangeNodeHaloAdd is called right after the kernel.
    size_t startElem = s.domain.startIndex();
    size_t numLocal  = s.domain.localElementCount();
    int eBlocks = numLocal > 0 ? int((numLocal + s.blockSize - 1) / s.blockSize) : 0;
    int nodeBlocks = (s.nodeCount + s.blockSize - 1) / s.blockSize;

    cstone::DeviceVector<RealType> d_divAcc(s.nodeCount, RealType(0));
    if (eBlocks > 0) {
        computeDivergencePerNodeKernel<KeyType, RealType, ElementTag><<<eBlocks, s.blockSize>>>(
            c0, c1, c2, c3, c4, c5, c6, c7,
            d_u.data(), d_v.data(), d_w.data(),
            s.d_areaVec_x.data(), s.d_areaVec_y.data(), s.d_areaVec_z.data(),
            d_divAcc.data(), startElem, numLocal);
        cudaDeviceSynchronize();
    }
    s.domain.reverseExchangeNodeHaloAdd(d_divAcc);
    cstone::DeviceVector<RealType> d_divNorm(s.nodeCount, RealType(0));
    normalizeDivergencePerNodeKernel<RealType><<<nodeBlocks, s.blockSize>>>(
        d_divAcc.data(), s.d_massNode.data(),
        s.d_node_to_dof.data(), d_own.data(),
        d_divNorm.data(), s.nodeCount);
    cudaDeviceSynchronize();
    outMax = maxOwnedInteriorAbs<KeyType, RealType, ElementTag>(s, d_divNorm);
    outRms = rmsOwnedInterior1<KeyType, RealType, ElementTag>(s, d_divNorm);
}

// =============================================================================
// Per-node vorticity magnitude |omega| = |curl(u)|. Three SCS-gradient passes
// (one per velocity component) give the 9-component velocity gradient tensor;
// the curl is then assembled per node. Uses the same scatter -> reverse-halo
// -> periodic-pair-sum -> normalize-by-mass pipeline as the predictor's
// grad(p), so it inherits the periodic and ghost handling automatically.
// d_omegaMag is resized to nodeCount and overwritten; owned-node values are
// the true vorticity magnitude; ghost slots are zeroed by the normalize step.
// =============================================================================
template<typename KeyType, typename RealType, typename ElementTag = HexTag>
void computeVorticityMagnitudePerNode(NSStepper<KeyType, RealType, ElementTag>& s,
                                      cstone::DeviceVector<RealType>& d_u,
                                      cstone::DeviceVector<RealType>& d_v,
                                      cstone::DeviceVector<RealType>& d_w,
                                      cstone::DeviceVector<RealType>& d_omegaMag)
{
    const auto& d_nodeOwnership = s.ownershipMap();
    const auto& d_conn          = s.domain.getElementToNodeConnectivity();
    // connPtrs gives NodesPerElem pointers; c4..c7 stay nullptr for tet (the
    // templated Phase-1 kernels read c0..c3 only when ElementTag==TetTag).
    auto cp = connPtrs<ElementTag, KeyType>(d_conn);
    const KeyType* c0 = cp[0]; const KeyType* c1 = cp[1];
    const KeyType* c2 = cp[2]; const KeyType* c3 = cp[3];
    const KeyType* c4 = nullptr; const KeyType* c5 = nullptr;
    const KeyType* c6 = nullptr; const KeyType* c7 = nullptr;
    if constexpr (std::is_same_v<ElementTag, HexTag>) { c4 = cp[4]; c5 = cp[5]; c6 = cp[6]; c7 = cp[7]; }
    // OWNED-only per-element scatter (proven-green pattern, commit 5da5d6a).
    // Looping owned+halo would double-count shared rank-boundary faces because
    // reverseExchangeNodeHaloAdd is called right after the kernel.
    const size_t startElem = s.domain.startIndex();
    const size_t numLocal  = s.domain.localElementCount();
    const int nodeBlocks   = (s.nodeCount + s.blockSize - 1) / s.blockSize;
    const int eBlocks      = numLocal > 0 ? int((numLocal + s.blockSize - 1) / s.blockSize) : 0;

    if (d_omegaMag.size() != s.nodeCount) d_omegaMag.resize(s.nodeCount);

    auto gradScalar = [&] (const RealType* qNode,
                           cstone::DeviceVector<RealType>& gx,
                           cstone::DeviceVector<RealType>& gy,
                           cstone::DeviceVector<RealType>& gz)
    {
        cstone::DeviceVector<RealType> gxAcc(s.nodeCount, RealType(0));
        cstone::DeviceVector<RealType> gyAcc(s.nodeCount, RealType(0));
        cstone::DeviceVector<RealType> gzAcc(s.nodeCount, RealType(0));
        if (eBlocks > 0)
        {
            computeGradientPerNodeKernel<KeyType, RealType, ElementTag><<<eBlocks, s.blockSize>>>(
                c0, c1, c2, c3, c4, c5, c6, c7, qNode,
                s.d_areaVec_x.data(), s.d_areaVec_y.data(), s.d_areaVec_z.data(),
                gxAcc.data(), gyAcc.data(), gzAcc.data(),
                startElem, numLocal);
            cudaDeviceSynchronize();
        }
        s.domain.reverseExchangeNodeHaloAdd(gxAcc);
        s.domain.reverseExchangeNodeHaloAdd(gyAcc);
        s.domain.reverseExchangeNodeHaloAdd(gzAcc);
        maybePeriodicSum<KeyType, RealType, ElementTag>(s, gxAcc);
        maybePeriodicSum<KeyType, RealType, ElementTag>(s, gyAcc);
        maybePeriodicSum<KeyType, RealType, ElementTag>(s, gzAcc);
        normalizeGradientPerNodeKernel<RealType><<<nodeBlocks, s.blockSize>>>(
            gxAcc.data(), gyAcc.data(), gzAcc.data(),
            s.d_massNode.data(),
            s.d_node_to_dof.data(), d_nodeOwnership.data(),
            gx.data(), gy.data(), gz.data(),
            s.nodeCount);
        cudaDeviceSynchronize();
    };

    // Ghosts of u/v/w must be current before SCS scatters read q_f = 1/2(q[L]+q[R]).
    s.domain.exchangeNodeHalo(d_u);
    s.domain.exchangeNodeHalo(d_v);
    s.domain.exchangeNodeHalo(d_w);

    cstone::DeviceVector<RealType> dudx(s.nodeCount), dudy(s.nodeCount), dudz(s.nodeCount);
    cstone::DeviceVector<RealType> dvdx(s.nodeCount), dvdy(s.nodeCount), dvdz(s.nodeCount);
    cstone::DeviceVector<RealType> dwdx(s.nodeCount), dwdy(s.nodeCount), dwdz(s.nodeCount);
    gradScalar(d_u.data(), dudx, dudy, dudz);
    gradScalar(d_v.data(), dvdx, dvdy, dvdz);
    gradScalar(d_w.data(), dwdx, dwdy, dwdz);

    // omega = (dwdy - dvdz, dudz - dwdx, dvdx - dudy); |omega| per node.
    const RealType* aP = dudy.data(); const RealType* bP = dudz.data();
    const RealType* cP = dvdx.data(); const RealType* dP = dvdz.data();
    const RealType* eP = dwdx.data(); const RealType* fP = dwdy.data();
    RealType* outP = d_omegaMag.data();
    thrust::for_each(thrust::device,
        thrust::counting_iterator<size_t>(0),
        thrust::counting_iterator<size_t>(s.nodeCount),
        [aP, bP, cP, dP, eP, fP, outP] __device__ (size_t i) {
            RealType wx = fP[i] - dP[i];
            RealType wy = bP[i] - eP[i];
            RealType wz = cP[i] - aP[i];
            outP[i] = sqrt(wx * wx + wy * wy + wz * wz);
        });
    cudaDeviceSynchronize();
}

// MARS_UMAX_PROFILE=1 -- speed percentiles + what KIND of node carries u_max.
// u_max is a single node with zero noise rejection: a handful of bad cells own it
// completely, while u_rms averages them away. If u_999 sits far below u_max the
// peak is an artifact, not a flow feature. Percentiles are per-rank and reduced
// with MAX, so they are an upper bound, not an exact global quantile -- enough to
// tell a spike from a jet. Owned nodes only; no coordinates are ever printed.
template<typename KeyType, typename RealType, typename ElementTag>
void reportSpeedProfile(NSStepper<KeyType, RealType, ElementTag>& s)
{
    static const bool on = std::getenv("MARS_UMAX_PROFILE") != nullptr;
    if (!on || s.nodeCount == 0) return;

    const uint8_t* own = s.ownershipMap().data();
    const RealType* up = s.d_u.data();
    const RealType* vp = s.d_v.data();
    const RealType* wp = s.d_w.data();

    thrust::device_vector<RealType> sp(s.nodeCount);
    thrust::transform(thrust::device,
        thrust::counting_iterator<size_t>(0),
        thrust::counting_iterator<size_t>(s.nodeCount),
        sp.begin(),
        [own, up, vp, wp] __device__ (size_t i) -> RealType {
            if (own[i] != 1) return RealType(-1);
            return sqrt(up[i]*up[i] + vp[i]*vp[i] + wp[i]*wp[i]);
        });

    // argmax BEFORE sorting -- we need the node id, not just the value.
    auto maxIt      = thrust::max_element(thrust::device, sp.begin(), sp.end());
    size_t maxNode  = size_t(maxIt - sp.begin());
    RealType uMaxLoc = *maxIt;

    thrust::sort(thrust::device, sp.begin(), sp.end());
    // ghosts were tagged -1 and sort to the front
    size_t nBad = size_t(mars::count(sp.begin(), sp.end(), RealType(-1)));
    size_t nOwn = s.nodeCount - nBad;
    if (nOwn == 0) return;
    auto pct = [&](double f) -> RealType {
        size_t k = nBad + size_t(f * double(nOwn - 1));
        return sp[k];
    };
    double p50 = double(pct(0.50)), p90 = double(pct(0.90));
    double p99 = double(pct(0.99)), p999 = double(pct(0.999));
    double umax = double(uMaxLoc);

    double loc[5] = {p50, p90, p99, p999, umax}, glb[5] = {0,0,0,0,0};
    MPI_Allreduce(loc, glb, 5, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);

    // Which kind of node owns the peak? Built once from the BC lists.
    static std::vector<uint8_t> cls;
    if (cls.size() != s.nodeCount)
    {
        cls.assign(s.nodeCount, 0);   // 0 = interior
        for (int li : s.wallNodes)   if (li >= 0 && (size_t)li < s.nodeCount) cls[li] = 1;
        for (int li : s.outletNodes) if (li >= 0 && (size_t)li < s.nodeCount) cls[li] = 2;
        for (int li : s.inletNodes)  if (li >= 0 && (size_t)li < s.nodeCount) cls[li] = 3;
    }
    // Local cell size at the peak node vs the median, from the lumped mass
    // (= dual-cell volume), as h ~ V^(1/3). h_peak/h_med << 1 means the peak sits
    // in a REFINED region; ~1 or above means it sits where the mesh is coarse and
    // the peak is probably not resolved. Scalars only -- no coordinates leave.
    double hPeak = 0.0, hMed = 0.0;
    // d_massNode is per NODE; d_mass is per owned DOF -- do not mix them here.
    if (s.d_massNode.size() == s.nodeCount)
    {
        RealType mPeak = 0;
        cudaMemcpy(&mPeak, s.d_massNode.data() + maxNode, sizeof(RealType), cudaMemcpyDeviceToHost);
        hPeak = (double(mPeak) > 0.0) ? std::cbrt(double(mPeak)) : 0.0;

        thrust::device_vector<RealType> mv(s.nodeCount);
        const RealType* mp = s.d_massNode.data();
        thrust::transform(thrust::device,
            thrust::counting_iterator<size_t>(0),
            thrust::counting_iterator<size_t>(s.nodeCount),
            mv.begin(),
            [own, mp] __device__ (size_t i) -> RealType {
                return (own[i] == 1) ? mp[i] : RealType(-1);
            });
        thrust::sort(thrust::device, mv.begin(), mv.end());
        size_t nb = size_t(mars::count(mv.begin(), mv.end(), RealType(-1)));
        size_t no = s.nodeCount - nb;
        if (no > 0)
        {
            RealType mMed = mv[nb + no / 2];
            hMed = (double(mMed) > 0.0) ? std::cbrt(double(mMed)) : 0.0;
        }
    }

    // only the rank actually holding the global max gets to name the node kind
    int kindCode = (maxNode < cls.size()) ? int(cls[maxNode]) : 0;
    int mine     = (double(uMaxLoc) >= glb[4] * (1.0 - 1e-12)) ? s.rank : s.numRanks;
    int owner    = s.numRanks;
    MPI_Allreduce(&mine, &owner, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    MPI_Bcast(&kindCode, 1, MPI_INT, (owner < s.numRanks) ? owner : 0, MPI_COMM_WORLD);
    // h_peak lives on the owning rank only; h_med is per-rank, take the max as a scale
    MPI_Bcast(&hPeak, 1, MPI_DOUBLE, (owner < s.numRanks) ? owner : 0, MPI_COMM_WORLD);
    { double t = hMed; MPI_Allreduce(&t, &hMed, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD); }
    const char* kindBuf = (kindCode == 1) ? "wall"
                        : (kindCode == 2) ? "outlet"
                        : (kindCode == 3) ? "inlet" : "interior";

    if (s.rank == 0)
        std::cout << "  [u-profile] p50=" << std::scientific << std::setprecision(3) << glb[0]
                  << " p90=" << glb[1] << " p99=" << glb[2] << " p999=" << glb[3]
                  << " max=" << glb[4]
                  << "  max/p999=" << std::fixed << std::setprecision(2) << (glb[3] > 0 ? glb[4]/glb[3] : 0.0)
                  << "  peak-node=" << kindBuf
                  << std::scientific << std::setprecision(2)
                  << "  h_peak=" << hPeak << " h_med=" << hMed
                  << std::fixed << std::setprecision(2)
                  << " (h_peak/h_med=" << (hMed > 0 ? hPeak/hMed : 0.0) << ")"
                  << std::defaultfloat << "\n";
}

#include "mars_outlet_correction.hpp"

template<typename KeyType, typename RealType, typename ElementTag>
void validateOutletPressureLift(const NSStepper<KeyType, RealType, ElementTag>& s)
{
    if (!s.outletPressureLift) return;
    using Stepper = NSStepper<KeyType, RealType, ElementTag>;
    // AddT has eliminated boundary columns without lifting the interior RHS.
    // Matrix-free DDT replaces only rows, so its CG solve cannot accept this lift.
    int bad = s.solverKind != SolverKind::Hypre || s.pressureSolve != PressureSolveKind::DDT || s.nnzDDT == 0 ||
              std::getenv("MARS_HYPRE_USE_DDT") != nullptr || s.bcKind != Stepper::BCKind::Pump || !s.outletDoNothing ||
              s.pumpDp != RealType(0) || s.nCorrectors != 1 || s.rotationalPressureCorrection || s.useFemProjection ||
              s.outletBeta >= RealType(0) || s.fluxNeumann || s.pressurePinDof >= 0;
#ifndef MARS_ENABLE_HYPRE
    bad = 1;
#endif
    if (s.d_pPhiTargetDof.size() != size_t(s.numOwnedDofs) || s.d_isPressureBdryDof.size() != size_t(s.numOwnedDofs))
        bad = 1;
    else if (s.numOwnedDofs > 0)
    {
        const auto* target = s.d_pPhiTargetDof.data();
        const auto* mask   = s.d_isPressureBdryDof.data();
        bad |= mars::transformReduce(
            thrust::counting_iterator<int>(0), thrust::counting_iterator<int>(s.numOwnedDofs),
            [target, mask] __device__(int i) -> int { return mask[i] && !isfinite(target[i]); }, 0,
            thrust::maximum<int>());
    }
    int global = 0;
    MPI_Allreduce(&bad, &global, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if (global)
        throw std::invalid_argument("outletPressureLift requires finite owned targets and the single-corrector "
                                    "Pump/do-nothing DDT/Hypre K/GMRES path");
}

// The face-flux projection's configuration, collectively, before a step changes anything:
//   - Hypre's assembled operator (DDT assembled into Apre, or K), solved with GMRES (forced: the outlet
//     rows are row-only), without MARS_HYPRE_USE_DDT;
//   - the corrector's gradient the outlet rows assume: the difference (divT) form. DDT always uses it;
//     K needs useLegacyGradient = false (the legacy gradient carries its own boundary closure, which
//     doubles the outlet correction against the operator);
//   - none of the options setup refuses (Rhie-Chow/VMS, FEM projection, periodic, outlet beta);
//   - a pressure gauge: eligible outlets (their rows fix the level) and no pin, or no eligible outlet
//     and a pin (a real row of the operator);
//   - face-flux convection (faceFluxConvection) only with implicitAdvection: it is assembled into the
//     velocity matrix, so without it the step would silently run the explicit nodal advection;
//   - the backflow beta per node (d_faceFluxBackflowBetaNode) on every local node of every rank, or empty
//     on all of them.
// Throws std::invalid_argument on every rank.
template<typename KeyType, typename RealType, typename ElementTag>
void validateFaceFlux(NSStepper<KeyType, RealType, ElementTag>& s)
{
    if (!s.useFaceFlux) return;
    using Stepper = NSStepper<KeyType, RealType, ElementTag>;
    int bad = s.solverKind != SolverKind::Hypre || (s.pressureSolve == PressureSolveKind::DDT && s.nnzDDT == 0) ||
              (s.pressureSolve == PressureSolveKind::K && s.useLegacyGradient) ||
              std::getenv("MARS_HYPRE_USE_DDT") != nullptr || s.useRhieChow || s.useVMSStab || s.useRcImplicit ||
              s.useRcOnly || s.useRcBlend || s.useFemProjection || s.bcKind == Stepper::BCKind::Periodic ||
              s.outletBeta >= RealType(0);
#ifndef MARS_ENABLE_HYPRE
    bad = 1;
#endif
    faceFluxEnsureOutlets(s);  // collective: the eligible outlets over all ranks
    int pin = s.pressurePinDof >= 0 ? 1 : 0, anyPin = 0;
    MPI_Allreduce(&pin, &anyPin, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if ((s.faceFluxOutletCount == 0) == (anyPin == 0)) bad = 1;
    const size_t betas = s.d_faceFluxBackflowBetaNode.size();
    int flags[5] = {bad, s.faceFluxConvection && !s.implicitAdvection ? 1 : 0,
                    betas != 0 && betas != s.nodeCount ? 1 : 0,   // a wrong size
                    betas != 0 ? 1 : 0,                           // set here ...
                    betas == 0 && s.nodeCount != 0 ? 1 : 0};      // ... and missing here
    MPI_Allreduce(MPI_IN_PLACE, flags, 5, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if (flags[1])
        throw std::invalid_argument("faceFluxConvection requires implicitAdvection: the convection on the stored face "
                                    "flux is assembled into the velocity matrix");
    if (flags[2] || (flags[3] && flags[4]))
        throw std::invalid_argument("d_faceFluxBackflowBetaNode must hold every local node, ghosts included (nodeCount), "
                                    "on every rank, or be empty on all of them (then faceFluxBackflowBeta)");
    if (flags[0])
        throw std::invalid_argument("useFaceFlux requires Hypre's assembled pressure operator (assembled DDT, or K with "
                                    "the divT gradient: useLegacyGradient = false), no MARS_HYPRE_USE_DDT, none of the "
                                    "Rhie-Chow/VMS/FEM-projection/periodic/outlet-beta options, and a pressure gauge: "
                                    "eligible pressure outlets, or a pin when there is none");
}

template<typename KeyType, typename RealType, typename ElementTag = HexTag>
void runNsStep(NSStepper<KeyType, RealType, ElementTag>& s, RealType dt, RealType nu, RealType rho)
{
    validateOutletPressureLift(s);
    validatePenalisedProjection(s, dt);
    validateFaceFlux(s);
    s.nuCached = nu;
    bool dbg = (g_nsDebugStepsLeft > 0);

    // ENTRY: state of u^n, p^n before the step.
    // IMPORTANT: keOwned / divMaxAndRmsOwned / computeWeightedL2Norm all do an
    // MPI_Allreduce internally. They MUST be called on EVERY rank or the
    // collective deadlocks. Compute on all ranks; print only on rank 0.
    // (maxAbsOwned is a local thrust reduce -- no collective -- so it can stay
    // inside the rank-0 print.)
    if (dbg)
    {
        RealType KE_n      = keOwned<KeyType, RealType, ElementTag>(s, s.d_u, s.d_v, s.d_w);
        RealType div_n_max = 0, div_n_rms = 0;
        divMaxAndRmsOwned<KeyType, RealType, ElementTag>(s, s.d_u, s.d_v, s.d_w, div_n_max, div_n_rms);
        if (s.rank == 0)
            std::cout << "    [ns-dbg ENTRY] KE_n=" << std::scientific << std::setprecision(6) << KE_n
                      << " |u_n|max=" << maxAbsOwned(s.d_u, s.nodeCount)
                      << " |p_n|max=" << maxAbsOwned(s.d_p, s.nodeCount)
                      << " div(u_n)max=" << div_n_max
                      << " div(u_n)rms=" << div_n_rms << "\n";
    }

    // ---- Picard / deferred-correction sweeps ----
    // Sweep 0 evaluates the advection at u^n (the classic explicit pass). Every
    // later sweep re-evaluates it at the latest u**, so the fixed point has the
    // BJ flux evaluated at the NEW time level. Convergence is measured on how
    // much u** moves between sweeps.
    const int picardSweeps = (s.nPicard > 1) ? s.nPicard : 1;
    s.lastPicardSweeps = 0;
    s.lastPicardRes    = RealType(0);
    for (int sweep = 0; sweep < picardSweeps; ++sweep)
    {
        s.picardAdvAtIterate = (sweep > 0);
        if (picardSweeps > 1 && sweep > 0)
        {
            if (s.d_picardPrevU.size() != s.nodeCount)
            {
                s.d_picardPrevU.resize(s.nodeCount);
                s.d_picardPrevV.resize(s.nodeCount);
                s.d_picardPrevW.resize(s.nodeCount);
            }
            thrust::copy(thrust::device,
                thrust::device_pointer_cast(s.d_uStarStar.data()),
                thrust::device_pointer_cast(s.d_uStarStar.data() + s.nodeCount),
                thrust::device_pointer_cast(s.d_picardPrevU.data()));
            thrust::copy(thrust::device,
                thrust::device_pointer_cast(s.d_vStarStar.data()),
                thrust::device_pointer_cast(s.d_vStarStar.data() + s.nodeCount),
                thrust::device_pointer_cast(s.d_picardPrevV.data()));
            thrust::copy(thrust::device,
                thrust::device_pointer_cast(s.d_wStarStar.data()),
                thrust::device_pointer_cast(s.d_wStarStar.data() + s.nodeCount),
                thrust::device_pointer_cast(s.d_picardPrevW.data()));
            cudaDeviceSynchronize();
        }

    runPredictorStep<KeyType, RealType, ElementTag>(s, dt, rho);
    if (dbg)
    {
        RealType KE_star      = keOwned<KeyType, RealType, ElementTag>(s, s.d_uStar, s.d_vStar, s.d_wStar);
        RealType div_star_max = 0, div_star_rms = 0;
        divMaxAndRmsOwned<KeyType, RealType, ElementTag>(s, s.d_uStar, s.d_vStar, s.d_wStar, div_star_max, div_star_rms);
        if (s.rank == 0)
            std::cout << "    [ns-dbg PRED ] KE*=" << KE_star
                      << " |u*|max="    << maxAbsOwned(s.d_uStar, s.nodeCount)
                      << " |gP|max="    << maxAbsOwned(s.d_gradPx, s.nodeCount)
                      << " div(u*)max=" << div_star_max
                      << " div(u*)rms=" << div_star_rms << "\n";
    }

    runImplicitDiffusionStep<KeyType, RealType, ElementTag>(s, dt);
    if (dbg)
    {
        RealType KE_ss      = keOwned<KeyType, RealType, ElementTag>(s, s.d_uStarStar, s.d_vStarStar, s.d_wStarStar);
        RealType div_ss_max = 0, div_ss_rms = 0;
        divMaxAndRmsOwned<KeyType, RealType, ElementTag>(s, s.d_uStarStar, s.d_vStarStar, s.d_wStarStar, div_ss_max, div_ss_rms);
        if (s.rank == 0)
            std::cout << "    [ns-dbg DIFF ] KE**=" << KE_ss
                      << " |u**|max="    << maxAbsOwned(s.d_uStarStar, s.nodeCount)
                      << " div(u**)max=" << div_ss_max
                      << " div(u**)rms=" << div_ss_rms
                      << " cg_uvw="      << s.lastUIters << "/" << s.lastVIters << "/" << s.lastWIters << "\n";
    }

        s.lastPicardSweeps = sweep + 1;
        if (picardSweeps > 1 && sweep > 0)
        {
            const uint8_t* own = s.ownershipMap().data();
            const RealType* un = s.d_uStarStar.data();
            const RealType* vn = s.d_vStarStar.data();
            const RealType* wn = s.d_wStarStar.data();
            const RealType* pu = s.d_picardPrevU.data();
            const RealType* pv = s.d_picardPrevV.data();
            const RealType* pw = s.d_picardPrevW.data();
            double locD = mars::transformReduce(thrust::counting_iterator<size_t>(0),
                thrust::counting_iterator<size_t>(s.nodeCount),
                [own, un, vn, wn, pu, pv, pw] __device__ (size_t i) -> double {
                    if (own[i] != 1) return 0.0;
                    double dx = double(un[i]) - double(pu[i]);
                    double dy = double(vn[i]) - double(pv[i]);
                    double dz = double(wn[i]) - double(pw[i]);
                    return sqrt(dx*dx + dy*dy + dz*dz);
                }, 0.0, thrust::maximum<double>());
            double locN = mars::transformReduce(thrust::counting_iterator<size_t>(0),
                thrust::counting_iterator<size_t>(s.nodeCount),
                [own, un, vn, wn] __device__ (size_t i) -> double {
                    if (own[i] != 1) return 0.0;
                    return sqrt(double(un[i])*double(un[i])
                              + double(vn[i])*double(vn[i])
                              + double(wn[i])*double(wn[i]));
                }, 0.0, thrust::maximum<double>());
            double gD = 0, gN = 0;
            MPI_Allreduce(&locD, &gD, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
            MPI_Allreduce(&locN, &gN, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
            s.lastPicardRes = RealType((gN > 0.0) ? (gD / gN) : gD);
            if (double(s.lastPicardRes) < double(s.picardTol)) break;
        }
    }
    // leave the flag clean so the next timestep starts from u^n again
    s.picardAdvAtIterate = false;
    if (s.nPicard > 1 && s.rank == 0 && std::getenv("MARS_PICARD_TRACE"))
        std::cout << "  [picard] sweeps=" << s.lastPicardSweeps
                  << " res=" << std::scientific << std::setprecision(3)
                  << double(s.lastPicardRes) << std::defaultfloat
                  << " (tol=" << double(s.picardTol) << ")\n";

    // SIMPLE-style OUTER ITERATION for the stabilized (Rhie-Chow / VMS) path.
    //
    // The stabilization term is explicit and evaluated at the CURRENT pressure. OpenAccel gets
    // away with that because SIMPLE re-converges the pressure inside the time step, so the lag
    // closes before the step ends. A single-correction projection never closes it, and whatever
    // the term leaves behind stays in the divergence -- measured 2026-09-05: div*L/U = 2338 and
    // Q_out/Q_in = 1.293 with their own D coefficient, against a 2.16 / 1.025 baseline.
    //
    // Each extra pass re-evaluates the divergence (and with it the stabilization) at the UPDATED
    // p and the CORRECTED velocity, which is exactly what closes the lag. u** has to be refreshed
    // from u^{n+1} between passes or the solve would see the same right-hand side every time and
    // the loop would be a no-op.
    //
    // nCorrectors == 1 (default) runs the original single pass, kernel-for-kernel.
    const bool average_outlet = s.outletBeta >= RealType(0);
    const bool vmsOuter = !average_outlet && s.useVMSStab
                         && std::is_same_v<ElementTag, TetTag> && s.nCorrectors > 1;
    const int  nOuter   = average_outlet ? 0 : (vmsOuter ? s.nCorrectors : 1);
    // BDF2 keeps u^{n-1}, and the shuffle below normally runs after the (single) corrector, when
    // d_u still holds u^n. With outer passes the in-loop corrector overwrites d_u first, so the
    // snapshot has to be taken HERE or the time history silently becomes a corrected field.
    bool bdf2HistTaken = false;
    if ((vmsOuter || average_outlet) && s.useBdf2
        && s.d_u_nm1.size() == s.d_u.size()
        && s.d_v_nm1.size() == s.d_v.size()
        && s.d_w_nm1.size() == s.d_w.size())
    {
        thrust::copy(thrust::device, thrust::device_pointer_cast(s.d_u.data()), thrust::device_pointer_cast(s.d_u.data() + s.d_u.size()), thrust::device_pointer_cast(s.d_u_nm1.data()));
        thrust::copy(thrust::device, thrust::device_pointer_cast(s.d_v.data()), thrust::device_pointer_cast(s.d_v.data() + s.d_v.size()), thrust::device_pointer_cast(s.d_v_nm1.data()));
        thrust::copy(thrust::device, thrust::device_pointer_cast(s.d_w.data()), thrust::device_pointer_cast(s.d_w.data() + s.d_w.size()), thrust::device_pointer_cast(s.d_w_nm1.data()));
        bdf2HistTaken = true;
    }
    if (average_outlet) run_outlet_pressure_correction(s, dt, rho);
    refreshPenalisedPressureOperator<KeyType, RealType, ElementTag>(s, dt);
    for (int outer = 0; outer < nOuter; ++outer)
    {
        runPressureSolveStep<KeyType, RealType, ElementTag>(s, dt, rho);
        if (outer + 1 < nOuter)
        {
            runCorrectorStep<KeyType, RealType, ElementTag>(s, dt, rho);
            // u** := u^{n+1} so the next pass corrects the corrected field, not the predictor's.
            thrust::copy(thrust::device, thrust::device_pointer_cast(s.d_u.data()), thrust::device_pointer_cast(s.d_u.data() + s.d_u.size()), thrust::device_pointer_cast(s.d_uStarStar.data()));
            thrust::copy(thrust::device, thrust::device_pointer_cast(s.d_v.data()), thrust::device_pointer_cast(s.d_v.data() + s.d_v.size()), thrust::device_pointer_cast(s.d_vStarStar.data()));
            thrust::copy(thrust::device, thrust::device_pointer_cast(s.d_w.data()), thrust::device_pointer_cast(s.d_w.data() + s.d_w.size()), thrust::device_pointer_cast(s.d_wStarStar.data()));
            if (s.rank == 0 && std::getenv("MARS_SOLVE_TRACE"))
                std::cout << "    [vms-outer] pass " << (outer + 1) << "/" << nOuter
                          << " |phi|max=" << std::scientific
                          << double(maxAbsOwned(s.d_phi, s.nodeCount)) << std::defaultfloat
                          << "  (should shrink each pass)\n";
        }
    }
    if (dbg && s.rank == 0)
    {
        std::cout << "    [ns-dbg POIS ] |phi|max=" << maxAbsOwned(s.d_phi, s.nodeCount)
                  << " cg_p=" << s.lastPressureIters << "\n";
    }

    // [checker] Per-element mean-free pressure RMS = the checkerboard mode (the
    // exact quantity an inf-sup stabilizer penalizes). Smooth p -> 0; a growing
    // ratio of mean-free to total |p| is the checkerboard signature. Lets us SEE
    // a stabilizer kill the mode in a few steps instead of waiting for a blowup.
    // Tet-only, env-gated (MARS_CHECKER), rank 0.
    if (std::getenv("MARS_CHECKER") && s.rank == 0
        && std::is_same<ElementTag, TetTag>::value)
    {
        const auto& d_conn = s.domain.getElementToNodeConnectivity();
        auto cp = connPtrs<ElementTag, KeyType>(d_conn);
        const KeyType* c0 = cp[0]; const KeyType* c1 = cp[1];
        const KeyType* c2 = cp[2]; const KeyType* c3 = cp[3];
        const size_t startElem = s.domain.startIndex();
        const size_t numLocal  = s.domain.localElementCount();
        const RealType* pPtr   = s.d_p.data();
        const uint8_t* ownPtr  = s.domain.getNodeOwnershipMap().data();
        // sum over owned elements (owner = first node) of the mean-free energy
        // sum_i (p_i-meanP)^2 and the total p_i^2, as TWO scalar reductions (a
        // pair-returning device lambda needs its return type proclaimed in host
        // context -- scalar reductions avoid that). frac = sqrt(mf/tot).
        double mfSum = mars::transformReduce(thrust::counting_iterator<size_t>(0), thrust::counting_iterator<size_t>(numLocal),
            [c0,c1,c2,c3,startElem,pPtr,ownPtr] __device__ (size_t k) -> double {
                size_t e = startElem + k;
                KeyType n0=c0[e],n1=c1[e],n2=c2[e],n3=c3[e];
                if (ownPtr[n0] != 1) return 0.0;
                double p0=pPtr[n0],p1=pPtr[n1],p2=pPtr[n2],p3=pPtr[n3];
                double m=(p0+p1+p2+p3)*0.25;
                return (p0-m)*(p0-m)+(p1-m)*(p1-m)+(p2-m)*(p2-m)+(p3-m)*(p3-m);
            }, 0.0, thrust::plus<double>());
        double totSum = mars::transformReduce(thrust::counting_iterator<size_t>(0), thrust::counting_iterator<size_t>(numLocal),
            [c0,c1,c2,c3,startElem,pPtr,ownPtr] __device__ (size_t k) -> double {
                size_t e = startElem + k;
                KeyType n0=c0[e],n1=c1[e],n2=c2[e],n3=c3[e];
                if (ownPtr[n0] != 1) return 0.0;
                double p0=pPtr[n0],p1=pPtr[n1],p2=pPtr[n2],p3=pPtr[n3];
                return p0*p0+p1*p1+p2*p2+p3*p3;
            }, 0.0, thrust::plus<double>());
        double mfRms = std::sqrt(mfSum);
        double frac  = (totSum > 0) ? std::sqrt(mfSum / totSum) : 0.0;
        std::cout << "    [checker] mean-free p RMS=" << std::scientific << mfRms
                  << " frac=" << frac << std::defaultfloat
                  // frac is a RATIO of mean-free to total pressure energy, so it also falls when
                  // smooth |p| GROWS -- which is exactly the failure mode an uncancelled explicit
                  // stabilization produces. A falling frac alone is therefore not evidence that a
                  // stabilizer works; mfRms is the number that decides. Judge on mfRms, and only
                  // trust it alongside Q_out/Q_in and div*L/U.
                  << "   <- JUDGE ON mean-free p RMS, NOT frac (frac falls if |p| grows)\n";
    }

    // BDF2 velocity-history shuffle: snapshot u^n into u_{n-1} BEFORE the
    // corrector overwrites s.d_u with u^{n+1}. The advection-history copy
    // (advN -> advNm1) happens after the corrector since the advection slots
    // are only consumed by next step's predictor.
    if (!bdf2HistTaken && s.useBdf2
        && s.d_u_nm1.size() == s.d_u.size()
        && s.d_v_nm1.size() == s.d_v.size()
        && s.d_w_nm1.size() == s.d_w.size())
    {
        thrust::copy(thrust::device, thrust::device_pointer_cast(s.d_u.data()), thrust::device_pointer_cast(s.d_u.data() + s.d_u.size()), thrust::device_pointer_cast(s.d_u_nm1.data()));
        thrust::copy(thrust::device, thrust::device_pointer_cast(s.d_v.data()), thrust::device_pointer_cast(s.d_v.data() + s.d_v.size()), thrust::device_pointer_cast(s.d_v_nm1.data()));
        thrust::copy(thrust::device, thrust::device_pointer_cast(s.d_w.data()), thrust::device_pointer_cast(s.d_w.data() + s.d_w.size()), thrust::device_pointer_cast(s.d_w_nm1.data()));
    }

    if (!average_outlet) runCorrectorStep<KeyType, RealType, ElementTag>(s, dt, rho);
    if (dbg)
    {
        RealType KE_np1 = keOwned<KeyType, RealType, ElementTag>(s, s.d_u, s.d_v, s.d_w);   // collective: all ranks
        if (s.rank == 0)
        {
            std::cout << "    [ns-dbg CORR ] KE_(n+1)=" << KE_np1
                      << " |u_(n+1)|max=" << maxAbsOwned(s.d_u, s.nodeCount)
                      << " |p_(n+1)|max=" << maxAbsOwned(s.d_p, s.nodeCount)
                      << " div_max=" << s.lastDivMax << "\n";
            std::cout << std::defaultfloat;
        }
    }

    // BDF2 advection-history shuffle + bootstrap promotion.
    //   step 0  (BDF1): produces N(u^0) in advN. Save -> advNm1 for step 1.
    //   step >=1 (BDF2): produces N(u^n) in advN. Save -> advNm1 for step n+1.
    // After the shuffle advance bdfStep so the NEXT runNsStep call uses BDF2.
    if (s.useBdf2
        && s.d_advU_n.size() == s.nodeCount
        && s.d_advU_nm1.size() == s.nodeCount)
    {
        thrust::copy(thrust::device, thrust::device_pointer_cast(s.d_advU_n.data()), thrust::device_pointer_cast(s.d_advU_n.data() + s.d_advU_n.size()), thrust::device_pointer_cast(s.d_advU_nm1.data()));
        thrust::copy(thrust::device, thrust::device_pointer_cast(s.d_advV_n.data()), thrust::device_pointer_cast(s.d_advV_n.data() + s.d_advV_n.size()), thrust::device_pointer_cast(s.d_advV_nm1.data()));
        thrust::copy(thrust::device, thrust::device_pointer_cast(s.d_advW_n.data()), thrust::device_pointer_cast(s.d_advW_n.data() + s.d_advW_n.size()), thrust::device_pointer_cast(s.d_advW_nm1.data()));
        if (s.bdfStep < 1) s.bdfStep = 1;
    }

    if (g_nsDebugStepsLeft > 0) --g_nsDebugStepsLeft;
}

// =============================================================================
// L2 norm over owned interior+boundary DOFs (volume-weighted by lumped mass).
// Used for per-step |u|, |v|, |w|, |p| logging.
// =============================================================================

template<typename KeyType, typename RealType, typename ElementTag = HexTag>
RealType computeWeightedL2Norm(NSStepper<KeyType, RealType, ElementTag>& s,
                               const cstone::DeviceVector<RealType>& d_q)
{
    const auto& d_nodeOwnership = s.ownershipMap();
    cstone::DeviceVector<RealType> d_sq(s.numOwnedDofs, RealType(0));
    const int numOwnedDofs = s.numOwnedDofs;
    thrust::for_each(thrust::device,
                      thrust::counting_iterator<size_t>(0),
                      thrust::counting_iterator<size_t>(s.nodeCount),
                      [nodeToDof = s.d_node_to_dof.data(),
                       ownPtr    = d_nodeOwnership.data(),
                       mass      = s.d_mass.data(),
                       q         = d_q.data(),
                       out       = d_sq.data(),
                       numOwnedDofs] __device__(size_t i)
                      {
                          if (ownPtr[i] != 1) return;
                          int dof = nodeToDof[i];
                          if (dof < 0 || dof >= numOwnedDofs) return;
                          out[dof] = q[i] * q[i] * mass[dof];
                      });
    cudaDeviceSynchronize();
    auto sp = thrust::device_pointer_cast(d_sq.data());
    RealType localSum = mars::reduce(sp, sp + s.numOwnedDofs, RealType(0));
    RealType globalSum = 0;
    auto mpiType = std::is_same_v<RealType, double> ? MPI_DOUBLE : MPI_FLOAT;
    MPI_Allreduce(&localSum, &globalSum, 1, mpiType, MPI_SUM, MPI_COMM_WORLD);
    return std::sqrt(globalSum);
}
