#pragma once

// Incompressible Navier-Stokes on hex or tet meshes: CVFEM, one GPU per MPI rank.
// The solver behind the Poiseuille, Taylor-Green and lid-driven cavity examples.
//
// Velocity and pressure live at the nodes (equal order, collocated). Each hex
// contributes 12 sub-control faces f (area vector A_f from node L to node R)
// and 8 sub-control volumes (lumped mass M); each tet 6 faces, the median dual,
// and 4 volumes. NsElement describes both. The flow through a face is a
// stored flux F_f, and continuity is the balance of these fluxes:
//   D_F   face flux divergence   (D_F F)_L += F_f, (D_F F)_R -= F_f, plus inlets and outlets
//   G     nodal gradient         G p = -M^-1 D^T p, (D^T p)_L = (D^T p)_R += (p_L - p_R) / 2 A_f
//   K     CVFEM Laplacian        -(K p)_L = sum_f (grad p . A)_f, compact face gradients
//   N     skew-symmetric advection by the face fluxes F
//   Q     zeroes the velocity at nodes where it is prescribed
//
// On equal-order nodes the plain average A . (u_L + u_R) / 2 leaves the
// pressure checkerboard invisible. The stabilized (Rhie-Chow) face flux
//   F = A . (u_L + u_R) / 2 - h [ (grad p . A)_f - A . (Q G p_L + Q G p_R) / 2 ],  h = dtEff / rho,
// adds the difference between the compact and the averaged nodal pressure
// gradient: O(h^2) for smooth p, large for a checkerboard.
//
// One time step, BDF2 with extrapolated advection (BDF1 on the first step),
// dtEff = 2 dt / 3 (dt with BDF1):
//   predictor   u*  = BDF history + dtEff M^-1 (N_ext(F^n) - rho^-1 M Q G p^n)
//   viscous     (M / dtEff + nu K) u** = M u* / dtEff,    u** = prescribed where fixed
//   projection  K phi = -(rho / dtEff) (D_F F** + openings),   F** the stabilized flux of u**, p^n
//   corrector   F = F** - h (grad phi . A),  u = u** - h Q G phi,  p += phi
// K is the operator of the flux correction, so D_F F = 0 to the solver
// tolerance on any number of ranks. The nodal velocity follows the flux up to
// the stabilization.
//
// Parallel layout. Each rank assembles its own elements into its node slots:
// owned nodes, ghost copies of other ranks' nodes and, on a periodic mesh,
// several slots for one periodic point. The DofSpace maps slots to the unknowns
// (P) and back (P^T). Time step kernels scatter over the local elements and
// restrict; the constant matrices are assembled per rank over its slots and
// reduced to P^T A_local P by sending every copy's row to the owner of its DOF
// (DofSpace::restrictMatrix), with no sparse product. Both systems are solved with PCG
// and BoomerAMG.
//
// Red-refined meshes (hanging nodes). The DofSpace ties each hanging node to the
// corners of the coarse edge or face it lies on (P) and sums its rows into them
// (P^T). A coarse face that meets four finer hexes adds 12 faces of its own
// (mars_cvfem_hanging_element.hpp), a coarse tet face against four finer tets 6:
// the pieces where a coarse control volume touches a fine one. Each piece carries a stabilized flux like the sub-control
// faces, from a coarse corner to a hanging node, with the coarse element's
// gradient; its hanging end lands on the coarse corners with the hanging weights,
// so the pieces stay inside the coarse element. Continuity then holds on every
// control volume of the tied unknowns. With hex pieces the matrices are not
// symmetric, so both systems use GMRES; on tets they stay symmetric and use PCG.
// docs/design/cvfem_hanging_ns_ref.py is the reference.

#include "backend/distributed/unstructured/domain.hpp"
#include "backend/distributed/unstructured/fem/mars_cvfem_hex_kernel.hpp"
#include "backend/distributed/unstructured/fem/mars_cvfem_utils.hpp"
#include "backend/distributed/unstructured/fem/mars_hex_geometry.hpp"
#include "backend/distributed/unstructured/fem/mars_dof_space.hpp"
#include "backend/distributed/unstructured/fem/mars_cvfem_hanging.hpp"
#include "backend/distributed/unstructured/solvers/mars_hypre_amg_pcg_solver.hpp"

#include <thrust/binary_search.h>
#include <thrust/copy.h>
#include <thrust/count.h>
#include <thrust/device_vector.h>
#include <thrust/execution_policy.h>
#include <thrust/fill.h>
#include <thrust/functional.h>
#include <thrust/iterator/counting_iterator.h>
#include <thrust/iterator/transform_iterator.h>
#include <thrust/reduce.h>
#include <thrust/scan.h>
#include <thrust/sort.h>
#include <thrust/transform.h>
#include <thrust/unique.h>
#include <thrust/transform_reduce.h>
#include <thrust/tuple.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <mpi.h>
#include <type_traits>
#include <vector>
#include "backend/distributed/unstructured/utils/mars_gpu_reduce.hpp"

namespace mars
{
namespace fem
{

// ---------------------------------------------------------------------------
// Problem description
// ---------------------------------------------------------------------------

// Conditions at one node, from its position. The solver copies the value at
// the DOF slot to every copy of the node, so a periodic image takes the
// conditions of its master.
template<typename RealType>
struct NodeCondition
{
    bool velocityFixed   = false; // velocity prescribed
    RealType velocity[3] = {0, 0, 0};
    bool pressureFixed   = false; // p = 0
};

// No boundary conditions (a fully periodic box).
template<typename RealType>
struct FreeNodes
{
    __device__ NodeCondition<RealType> operator()(RealType, RealType, RealType) const { return {}; }
};

// An inlet or an outlet: the element faces on the plane x[axis] = position.
// The elements lie on the side +1 (x[axis] > position) or -1; the outward
// normal points the other way. Fluid crosses these faces; everywhere else the
// boundary is closed (walls) or periodic.
template<typename RealType>
struct Opening
{
    int axis;
    RealType position;
    int side;
};

template<typename RealType>
struct Box
{
    RealType lo[3];
    RealType hi[3];
    RealType extent() const { return std::max({hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]}); }
};

// Global bounding box of the node coordinates.
template<typename Domain>
auto boundingBox(const Domain& domain)
{
    using RealType           = std::decay_t<decltype(*domain.getNodeX().data())>;
    const RealType* coord[3] = {domain.getNodeX().data(), domain.getNodeY().data(), domain.getNodeZ().data()};
    const size_t n           = domain.getNodeCount();
    const RealType inf       = std::numeric_limits<RealType>::infinity();
    Box<RealType> box;
    for (int d = 0; d < 3; ++d)
    {
        RealType lo = mars::reduce(coord[d], coord[d] + n, inf, thrust::minimum<RealType>());
        RealType hi = mars::reduce(coord[d], coord[d] + n, -inf, thrust::maximum<RealType>());
        MPI_Allreduce(&lo, &box.lo[d], 1, mpiDatatype<RealType>(), MPI_MIN, MPI_COMM_WORLD);
        MPI_Allreduce(&hi, &box.hi[d], 1, mpiDatatype<RealType>(), MPI_MAX, MPI_COMM_WORLD);
    }
    return box;
}

// Elements [first, first + count); corner c of element e is node[c][e].
template<typename KeyType, int N = 8>
struct Elements
{
    const KeyType* node[N];
    size_t first;
    size_t count;
};

template<typename KeyType>
using HexElements = Elements<KeyType, 8>;

// Up to three pointers, one per velocity component.
template<typename T>
struct Components
{
    T c[3];
};

// The element as the solver sees it: its sub-control faces (from corner L to corner R), the weights
// (grad N_m . A) of the compact face gradient, and on a hanging mesh the flux pieces of a split side b
// (piece q, from a coarse corner to a hanging node).
template<class ElementTag>
struct NsElement;

template<>
struct NsElement<HexTag>
{
    static constexpr int nodes = 8, faces = 12, sides = 6, piecesPerSide = 12;
    __host__ __device__ static constexpr int left(int ip) { return hexLeftNode(ip); }
    __host__ __device__ static constexpr int right(int ip) { return hexRightNode(ip); }

    // The shape derivatives of the library's CVFEM kernels at the face's integration point.
    struct Shape
    {
        const double (*corner)[3];
        __device__ explicit Shape(const double (*c)[3])
            : corner(c)
        {
        }
        __device__ void weights(int ip, double a0, double a1, double a2, double w[8]) const
        {
            double dndx[8][3];
            computeShapeDerivatives(ip, corner, dndx);
            for (int m = 0; m < 8; ++m)
                w[m] = dndx[m][0] * a0 + dndx[m][1] * a1 + dndx[m][2] * a2;
        }
    };

    __device__ static cvfem_hex::PieceNodes pieceNodes(int b, int q) { return cvfem_hex::pieceNodes(b >> 1, b & 1, q); }

    // Area vector of the piece (out of the element) and its weights, with the gradient at the piece's centre.
    __device__ static void pieceGeometry(const double corner[8][3], int b, int q, double A[3], double w[8])
    {
        double s[3], g[8][3];
        cvfem_hex::pieceGeometry(corner, b >> 1, b & 1, q, A, s);
        cvfem_hex::gradients(corner, s, g);
        for (int m = 0; m < 8; ++m)
            w[m] = g[m][0] * A[0] + g[m][1] * A[1] + g[m][2] * A[2];
    }
};

template<>
struct NsElement<TetTag>
{
    static constexpr int nodes = 4, faces = 6, sides = 4, piecesPerSide = 6;
    // Edge ip in MARS's SCS order, as cvfem_tet::edgeEnd: 01, 12, 02, 03, 13, 23.
    __host__ __device__ static constexpr int left(int ip) { return ip == 1 || ip == 4 ? 1 : ip == 5 ? 2 : 0; }
    __host__ __device__ static constexpr int right(int ip) { return ip == 0 ? 1 : ip <= 2 ? 2 : 3; }

    // The gradients are constant on a tet, so they are computed once per element.
    struct Shape
    {
        double g[4][3];
        __device__ explicit Shape(const double (*X)[3]) { cvfem_tet::gradients(X, g); }
        __device__ void weights(int, double a0, double a1, double a2, double w[4]) const
        {
            for (int m = 0; m < 4; ++m)
                w[m] = g[m][0] * a0 + g[m][1] * a1 + g[m][2] * a2;
        }
    };

    // Side b is the face opposite corner b. Each corner x of a split face sends two pieces, to the midpoints of
    // its two edges in the face (q = 2 x' + k, x' the corner's rank in the face). The parts of the coarse face
    // between x's control volume and a midpoint's fine one are flat and add up to 1/8 of the face area, with the
    // coarse gradient (docs/design/cvfem_hanging_tet_ref.py), so one piece carries both.
    __device__ static void sideCorners(int b, int c[3])
    {
        int k = 0;
        for (int i = 0; i < 4; ++i)
            if (i != b) c[k++] = i;
    }

    __device__ static cvfem_hex::PieceNodes pieceNodes(int b, int q)
    {
        int c[3];
        sideCorners(b, c);
        const int x = c[q >> 1];
        const int y = c[(q >> 1) == 0 ? 1 + (q & 1) : (q >> 1) == 1 ? 2 * (q & 1) : (q & 1)];
        return {x, 2, {x, y, 0, 0}, 0.5};
    }

    __device__ static void pieceGeometry(const double X[4][3], int b, int, double A[3], double w[4])
    {
        int c[3];
        sideCorners(b, c);
        double e1[3], e2[3];
        for (int d = 0; d < 3; ++d)
        {
            e1[d] = X[c[1]][d] - X[c[0]][d];
            e2[d] = X[c[2]][d] - X[c[0]][d];
        }
        A[0] = 0.0625 * (e1[1] * e2[2] - e1[2] * e2[1]);
        A[1] = 0.0625 * (e1[2] * e2[0] - e1[0] * e2[2]);
        A[2] = 0.0625 * (e1[0] * e2[1] - e1[1] * e2[0]);
        const double out = A[0] * (X[c[0]][0] - X[b][0]) + A[1] * (X[c[0]][1] - X[b][1]) +
                           A[2] * (X[c[0]][2] - X[b][2]);
        if (out < 0) A[0] = -A[0], A[1] = -A[1], A[2] = -A[2];
        Shape(X).weights(0, A[0], A[1], A[2], w);
    }
};

static_assert(NsElement<TetTag>::left(0) == 0 && NsElement<TetTag>::right(0) == 1 &&
              NsElement<TetTag>::left(1) == 1 && NsElement<TetTag>::right(1) == 2 &&
              NsElement<TetTag>::left(2) == 0 && NsElement<TetTag>::right(2) == 2 &&
              NsElement<TetTag>::left(3) == 0 && NsElement<TetTag>::right(3) == 3 &&
              NsElement<TetTag>::left(4) == 1 && NsElement<TetTag>::right(4) == 3 &&
              NsElement<TetTag>::left(5) == 2 && NsElement<TetTag>::right(5) == 3);


// ---------------------------------------------------------------------------
// Geometry
// ---------------------------------------------------------------------------

// hexJacobianDeterminant, hexSubVolume: mars_hex_geometry.hpp.

// Sub-volumes: hexSubVolume (mars_hex_geometry.hpp) on hexes, a quarter of the volume on tets.
template<typename KeyType, typename RealType, class ElementTag>
__global__ void nsMassKernel(Elements<KeyType, NsElement<ElementTag>::nodes> hex, const RealType* x,
                             const RealType* y, const RealType* z, RealType* mass)
{
    size_t k = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (k >= hex.count) return;
    size_t e = hex.first + k;
    if constexpr (std::is_same_v<ElementTag, TetTag>)
    {
        double X[4][3], g[4][3];
        for (int c = 0; c < 4; ++c)
        {
            KeyType n = hex.node[c][e];
            X[c][0]   = x[n];
            X[c][1]   = y[n];
            X[c][2]   = z[n];
        }
        const RealType quarter = RealType(0.25 * cvfem_tet::gradients(X, g));
        for (int c = 0; c < 4; ++c)
            atomicAdd(&mass[hex.node[c][e]], quarter);
    }
    else
    {
        RealType corner[8][3];
        for (int c = 0; c < 8; ++c)
        {
            KeyType n    = hex.node[c][e];
            corner[c][0] = x[n];
            corner[c][1] = y[n];
            corner[c][2] = z[n];
        }
        for (int c = 0; c < 8; ++c)
            atomicAdd(&mass[hex.node[c][e]], hexSubVolume(corner, c));
    }
}

// Outward area of the faces on an opening, per node. On a hex face each node
// gets its quarter (the sub-quad of node, edge midpoints and face centre), on a
// tet face its third. A face counts once, from the element on the opening's side.
template<typename KeyType, typename RealType, class ElementTag>
__global__ void nsOpeningAreaKernel(Elements<KeyType, NsElement<ElementTag>::nodes> hex, const RealType* x,
                                    const RealType* y, const RealType* z, Opening<RealType> opening,
                                    RealType tolerance, RealType* area)
{
    constexpr int N = NsElement<ElementTag>::nodes, onFace = N == 8 ? 4 : 3;
    size_t k = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (k >= hex.count) return;
    size_t e                 = hex.first + k;
    const RealType* coord[3] = {x, y, z};
    const int a = opening.axis, b = (a + 1) % 3, c = (a + 2) % 3;
    KeyType face[4];
    int onPlane = 0;
    for (int j = 0; j < N; ++j)
    {
        KeyType n  = hex.node[j][e];
        RealType d = coord[a][n] - opening.position;
        if (fabs(d) <= tolerance)
        {
            if (onPlane < onFace) face[onPlane] = n;
            ++onPlane;
        }
        else if (d * opening.side <= 0) return;
    }
    if (onPlane != onFace) return;
    if constexpr (N == 4)
    {
        const RealType third = RealType(0.5 / 3.0) *
                               fabs((coord[b][face[1]] - coord[b][face[0]]) * (coord[c][face[2]] - coord[c][face[0]]) -
                                    (coord[c][face[1]] - coord[c][face[0]]) * (coord[b][face[2]] - coord[b][face[0]]));
        for (int j = 0; j < 3; ++j)
            atomicAdd(&area[face[j]], -opening.side * third);
        return;
    }
    RealType cb = 0, cc = 0;
    for (int j = 0; j < 4; ++j)
    {
        cb += RealType(0.25) * coord[b][face[j]];
        cc += RealType(0.25) * coord[c][face[j]];
    }
    // The element's corner order does not give the face cycle; sort by angle.
    RealType angle[4];
    for (int j = 0; j < 4; ++j)
        angle[j] = atan2(coord[c][face[j]] - cc, coord[b][face[j]] - cb);
    for (int j = 1; j < 4; ++j)
        for (int i = j; i > 0 && angle[i] < angle[i - 1]; --i)
        {
            RealType t   = angle[i];
            angle[i]     = angle[i - 1];
            angle[i - 1] = t;
            KeyType f    = face[i];
            face[i]      = face[i - 1];
            face[i - 1]  = f;
        }
    for (int j = 0; j < 4; ++j)
    {
        KeyType n = face[j], next = face[(j + 1) % 4], prev = face[(j + 3) % 4];
        RealType nb    = RealType(0.5) * (coord[b][prev] - coord[b][next]);
        RealType nc    = RealType(0.5) * (coord[c][prev] - coord[c][next]);
        RealType share = RealType(0.5) * fabs((cb - coord[b][n]) * nc - (cc - coord[c][n]) * nb);
        atomicAdd(&area[n], -opening.side * share);
    }
}

// Outward face areas of an opening per node (component opening.axis), summed
// over the ranks. For measurements; the solver also folds periodic copies.
template<typename KeyType, typename RealType, typename Domain>
void openingFaceAreas(const Domain& domain, const Opening<RealType>& opening, RealType tolerance,
                      cstone::DeviceVector<RealType>& area)
{
    const size_t n = domain.getNodeCount();
    area.resize(n);
    cudaMemset(area.data(), 0, n * sizeof(RealType));
    const auto& conn = domain.getElementToNodeConnectivity();
    constexpr int N  = int(std::tuple_size_v<std::decay_t<decltype(conn)>>);
    using ElementTag = std::conditional_t<N == 8, HexTag, TetTag>;
    Elements<KeyType, N> hex{{}, domain.startIndex(), domain.localElementCount()};
    [&]<std::size_t... I>(std::index_sequence<I...>) { ((hex.node[I] = std::get<I>(conn).data()), ...); }
    (std::make_index_sequence<N>{});
    if (hex.count > 0)
        nsOpeningAreaKernel<KeyType, RealType, ElementTag><<<int((hex.count + 255) / 256), 256>>>(
            hex, domain.getNodeX().data(), domain.getNodeY().data(), domain.getNodeZ().data(), opening, tolerance,
            area.data());
    cudaCheckError();
    domain.reverseExchangeNodeHaloAdd(area);
    domain.exchangeNodeHalo(area);
}

// ---------------------------------------------------------------------------
// Setup kernels
// ---------------------------------------------------------------------------

template<typename RealType, class Rule>
__global__ void nsBoundaryKernel(size_t n, const RealType* x, const RealType* y, const RealType* z, Rule rule,
                                 RealType* flags, Components<RealType*> target)
{
    size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= n) return;
    NodeCondition<RealType> node = rule(x[i], y[i], z[i]);
    // Both flags packed in one number, so the DofSpace can copy them to every copy of the node.
    flags[i] = RealType((node.velocityFixed ? 1 : 0) + (node.pressureFixed ? 2 : 0));
    for (int d = 0; d < 3; ++d)
        target.c[d][i] = node.velocityFixed ? node.velocity[d] : RealType(0);
}

template<typename RealType>
__global__ void nsUnpackFlagsKernel(size_t n, const RealType* flags, uint8_t* velocityFixed, uint8_t* pressureFixed)
{
    size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= n) return;
    int f            = int(flags[i] + RealType(0.5));
    velocityFixed[i] = f & 1;
    pressureFixed[i] = (f >> 1) & 1;
}

// Nodes on neither of the two planes z = lo, hi.
template<typename RealType>
struct NsOffPlanes
{
    RealType lo, hi, eps;
    __device__ bool operator()(RealType z) const { return fabs(z - lo) > eps && fabs(z - hi) > eps; }
};

template<typename RealType>
__global__ void nsGlobalIdKernel(size_t n, const uint8_t* isDof, const int* dofIndex, long long dofStart, RealType* id)
{
    size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i < n) id[i] = isDof[i] ? RealType(dofStart + dofIndex[i]) : RealType(-1);
}

// The global DOF id of each slot as an integer, and the local row of each DOF slot (-1 for the
// other slots): what DofSpace::restrictMatrix needs to place every matrix entry.
template<typename RealType>
__global__ void nsSlotIdsKernel(size_t n, const uint8_t* isDof, const int* dofIndex, const RealType* gid,
                                long long* slotGid, int* slotDofRow)
{
    size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= n) return;
    slotGid[i]    = (long long)gid[i];
    slotDofRow[i] = isDof[i] ? dofIndex[i] : -1;
}

// With no p = 0 anywhere the pressure is only defined up to a constant: fix it
// at the DOF with global id 0.
template<typename RealType>
__global__ void nsPinFirstDofKernel(size_t n, const uint8_t* isDof, const RealType* gid, const uint8_t* pressureFixed,
                                    RealType* flag)
{
    size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i < n) flag[i] = pressureFixed[i] || (isDof[i] && gid[i] == RealType(0)) ? RealType(1) : RealType(0);
}

template<typename RealType>
__global__ void nsFlagFromRealKernel(size_t n, const RealType* flag, uint8_t* out)
{
    size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i < n) out[i] = flag[i] > RealType(0.5) ? 1 : 0;
}

template<typename KeyType, typename RealType, int N>
__device__ inline void nsCorners(const Elements<KeyType, N>& hex, size_t e, const RealType* x, const RealType* y,
                                 const RealType* z, KeyType n[N], double corner[N][3])
{
    for (int c = 0; c < N; ++c)
    {
        n[c]         = hex.node[c][e];
        corner[c][0] = x[n[c]];
        corner[c][1] = y[n[c]];
        corner[c][2] = z[n[c]];
    }
}

// (grad phi . A) at face ip is sum_m w[m] phi_m (NsElement::Shape).
template<class Shape, typename RealType>
__device__ inline void nsFaceWeights(const Shape& shape, int ip, const Components<const RealType*>& area, size_t f,
                                     double* w)
{
    shape.weights(ip, area.c[0][f], area.c[1][f], area.c[2][f], w);
}

// Face ip of local element k, F faces per element. Face-major on AMD, so the lanes of a wave read one face of
// consecutive elements in one coalesced access: on MI300A it cut the four face kernels of the hex channel case
// from 26.8 to 12.0 ms per step. On H100 the two layouts measured the same, so CUDA keeps k * F + ip.
#if defined(__HIPCC__)
inline constexpr bool nsFaceMajor = true;
#else
inline constexpr bool nsFaceMajor = false;
#endif

template<int F>
__host__ __device__ inline size_t nsFace(size_t k, int ip, size_t count)
{
    return nsFaceMajor ? size_t(ip) * count + k : k * F + ip;
}

// Area vectors of the 6 SCS of every local tet (cvfem_tet::scsArea), from L towards R.
template<typename KeyType, typename RealType>
__global__ void nsTetAreaKernel(Elements<KeyType, 4> tet, const RealType* x, const RealType* y, const RealType* z,
                                Components<RealType*> area)
{
    size_t k = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (k >= tet.count) return;
    KeyType n[4];
    double X[4][3];
    nsCorners(tet, tet.first + k, x, y, z, n, X);
    for (int ip = 0; ip < 6; ++ip)
    {
        double A[3];
        cvfem_tet::scsArea(X, ip, A);
        const size_t f = nsFace<6>(k, ip, tet.count);
        for (int d = 0; d < 3; ++d)
            area.c[d][f] = RealType(A[d]);
    }
}

// The pattern of the local slot matrix: (row << 32 | col) for every pair of corners of an element.
template<typename KeyType, int N>
__global__ void nsPatternKeysKernel(Elements<KeyType, N> hex, unsigned long long* keys)
{
    size_t k = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (k >= hex.count) return;
    size_t e = hex.first + k;
    unsigned long long n[N];
    for (int c = 0; c < N; ++c)
        n[c] = (unsigned long long)hex.node[c][e];
    for (int a = 0; a < N; ++a)
        for (int b = 0; b < N; ++b)
            keys[k * N * N + a * N + b] = (n[a] << 32) | n[b];
}

struct NsPatternCol
{
    HOST_DEVICE_FUN int operator()(unsigned long long key) const { return int(key & 0xffffffffull); }
};

struct NsRowKey
{
    HOST_DEVICE_FUN unsigned long long operator()(long long row) const { return (unsigned long long)row << 32; }
};

struct NsDiagonalKey
{
    HOST_DEVICE_FUN unsigned long long operator()(long long i) const { return ((unsigned long long)i << 32) | i; }
};

// Position of column c in a sorted CSR row.
__device__ inline int nsFindColumn(const int* cols, int begin, int end, int c)
{
    while (begin < end)
    {
        int mid = begin + (end - begin) / 2;
        if (cols[mid] < c) begin = mid + 1;
        else end = mid;
    }
    return begin;
}

// scale * K added into the local slot CSR. Entries in a removed row or column
// are left out: the Galerkin product keeps them empty and the removed DOFs get
// identity rows (nsDiagonalKernel). liftComps > 0 moves the removed columns of a
// free row to the right-hand side, -scale K_rc target_c, which keeps K symmetric.
template<typename KeyType, typename RealType, class ElementTag>
__global__ void nsLaplacianCsrKernel(Elements<KeyType, NsElement<ElementTag>::nodes> hex, const RealType* x,
                                     const RealType* y, const RealType* z, Components<const RealType*> area,
                                     RealType scale, const uint8_t* removed, Components<const RealType*> target,
                                     Components<RealType*> lift, int liftComps, const int* rowPtr, const int* cols,
                                     RealType* values)
{
    using E         = NsElement<ElementTag>;
    constexpr int N = E::nodes, F = E::faces;
    size_t k = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (k >= hex.count) return;
    KeyType n[N];
    double corner[N][3];
    nsCorners(hex, hex.first + k, x, y, z, n, corner);
    const typename E::Shape shape(corner);
    double Ke[N][N] = {};
    for (int ip = 0; ip < F; ++ip)
    {
        double w[N];
        nsFaceWeights(shape, ip, area, nsFace<F>(k, ip, hex.count), w);
        int L = E::left(ip), R = E::right(ip);
        for (int m = 0; m < N; ++m)
        {
            Ke[L][m] -= w[m];
            Ke[R][m] += w[m];
        }
    }
    for (int a = 0; a < N; ++a)
    {
        KeyType r = n[a];
        if (removed && removed[r]) continue;
        for (int b = 0; b < N; ++b)
        {
            KeyType c = n[b];
            if (removed && removed[c])
            {
                for (int d = 0; d < liftComps; ++d)
                    atomicAdd(&lift.c[d][r], RealType(-scale * Ke[a][b]) * target.c[d][c]);
                continue;
            }
            int pos = nsFindColumn(cols, rowPtr[r], rowPtr[r + 1], int(c));
            atomicAdd(&values[pos], RealType(scale * Ke[a][b]));
        }
    }
}

// The diagonal: + c M in free rows, 1 in the removed DOF rows (their copies stay
// empty, so P^T A P has an identity row and column there).
template<typename RealType>
__global__ void nsDiagonalKernel(size_t n, const uint8_t* isDof, const uint8_t* removed, const RealType* massLocal,
                                 RealType c, const int* rowPtr, const int* cols, RealType* values)
{
    size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= n) return;
    bool gone = removed && removed[i];
    if (!gone && !massLocal) return;
    int pos = nsFindColumn(cols, rowPtr[i], rowPtr[i + 1], int(i));
    if (gone)
    {
        if (isDof[i]) values[pos] = RealType(1);
    }
    else atomicAdd(&values[pos], c * massLocal[i]);
}

template<typename RealType>
__global__ void nsTestVectorKernel(size_t n, const uint8_t* isDof, const uint8_t* pressureFixed, const RealType* gid,
                                   long long seed, RealType* x)
{
    size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= n) return;
    long long g = (long long)gid[i];
    x[i] = isDof[i] && !pressureFixed[i] ? RealType(1) + RealType((g * seed) % 97) / RealType(97) : RealType(0);
}

// Slot values into DOF order.
template<typename T>
__global__ void nsToDofKernel(size_t n, const uint8_t* isDof, const int* dofIndex, const T* slot, T* dof)
{
    size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i < n && isDof[i]) dof[dofIndex[i]] = slot[i];
}

// ---------------------------------------------------------------------------
// Time step kernels. Element loops run over the local elements, with the face
// data of element k at nsFace(k, face, count); node loops over the DOF slots (isDof).
// ---------------------------------------------------------------------------

// The stabilized face flux F = A . (u_L + u_R) / 2 - h [ (grad p . A) + A . (g_L + g_R) / 2 ]
// with g = M^-1 D^T p = -G p the nodal gradient term, see the top of the file. The
// velocity and g have comps components; the compact gradient is always 3D (in
// planar flow p does not depend on z, so it adds nothing across z).
template<typename KeyType, typename RealType, class ElementTag>
__global__ void nsFaceFluxKernel(Elements<KeyType, NsElement<ElementTag>::nodes> hex, const RealType* x,
                                 const RealType* y, const RealType* z, Components<const RealType*> area, int comps,
                                 Components<const RealType*> u, const RealType* p, Components<const RealType*> g,
                                 RealType h, RealType* flux)
{
    using E         = NsElement<ElementTag>;
    constexpr int N = E::nodes, F = E::faces;
    size_t k = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (k >= hex.count) return;
    KeyType n[N];
    double corner[N][3];
    nsCorners(hex, hex.first + k, x, y, z, n, corner);
    const typename E::Shape shape(corner);
    for (int ip = 0; ip < F; ++ip)
    {
        size_t f = nsFace<F>(k, ip, hex.count);
        double w[N];
        nsFaceWeights(shape, ip, area, f, w);
        KeyType L = n[E::left(ip)], R = n[E::right(ip)];
        double average = 0, nodal = 0, compact = 0;
        for (int d = 0; d < comps; ++d)
        {
            average += 0.5 * (u.c[d][L] + u.c[d][R]) * area.c[d][f];
            nodal += 0.5 * (g.c[d][L] + g.c[d][R]) * area.c[d][f];
        }
        for (int m = 0; m < N; ++m)
            compact += w[m] * p[n[m]];
        flux[f] = RealType(average - h * (compact + nodal));
    }
}

// flux_f += c (grad phi . A)_f
template<typename KeyType, typename RealType, class ElementTag>
__global__ void nsFaceGradientKernel(Elements<KeyType, NsElement<ElementTag>::nodes> hex, const RealType* x,
                                     const RealType* y, const RealType* z, Components<const RealType*> area,
                                     const RealType* phi, RealType c, RealType* flux)
{
    using E         = NsElement<ElementTag>;
    constexpr int N = E::nodes, F = E::faces;
    size_t k = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (k >= hex.count) return;
    KeyType n[N];
    double corner[N][3];
    nsCorners(hex, hex.first + k, x, y, z, n, corner);
    const typename E::Shape shape(corner);
    for (int ip = 0; ip < F; ++ip)
    {
        size_t f = nsFace<F>(k, ip, hex.count);
        double w[N], gradient = 0;
        nsFaceWeights(shape, ip, area, f, w);
        for (int m = 0; m < N; ++m)
            gradient += w[m] * phi[n[m]];
        flux[f] += RealType(c * gradient);
    }
}

// D_F F: the flux through a face leaves node L and enters node R.
template<typename KeyType, typename RealType, class ElementTag>
__global__ void nsFaceDivergenceKernel(Elements<KeyType, NsElement<ElementTag>::nodes> hex, const RealType* flux,
                                       RealType* div)
{
    using E         = NsElement<ElementTag>;
    constexpr int F = E::faces;
    size_t k = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (k >= hex.count) return;
    size_t e = hex.first + k;
#pragma unroll
    for (int ip = 0; ip < F; ++ip)
    {
        KeyType L = hex.node[E::left(ip)][e], R = hex.node[E::right(ip)][e];
        RealType Ff = flux[nsFace<F>(k, ip, hex.count)];
        atomicAdd(&div[L], Ff);
        atomicAdd(&div[R], -Ff);
    }
}


// Skew-symmetric advection by the face fluxes: node L receives -F q_R / 2 and
// node R receives +F q_L / 2. Its kinetic energy production, sum_i q_i (N q)_i,
// cancels face by face. The face terms are summed per corner in registers first, so each hex does
// 8 atomic additions per component instead of 24: on the channel case this cut the kernel from 1.84 to
// 0.71 ms on MI300A and from 1.45 to 0.45 ms on H100.
template<typename KeyType, typename RealType, class ElementTag>
__global__ void nsAdvectionKernel(Elements<KeyType, NsElement<ElementTag>::nodes> hex, const RealType* flux,
                                  int comps, Components<const RealType*> u, Components<RealType*> adv)
{
    using E         = NsElement<ElementTag>;
    constexpr int N = E::nodes, F = E::faces;
    size_t k = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (k >= hex.count) return;
    size_t e = hex.first + k;
    KeyType n[N];
    RealType uc[N][3] = {};
#pragma unroll
    for (int c = 0; c < N; ++c)
    {
        n[c] = hex.node[c][e];
#pragma unroll
        for (int d = 0; d < 3; ++d)
            if (d < comps) uc[c][d] = u.c[d][n[c]];
    }
    RealType sum[N][3] = {};
#pragma unroll
    for (int ip = 0; ip < F; ++ip)
    {
        const int L = E::left(ip), R = E::right(ip);
        RealType Ff = flux[nsFace<F>(k, ip, hex.count)];
#pragma unroll
        for (int d = 0; d < 3; ++d)
            if (d < comps)
            {
                sum[L][d] += -RealType(0.5) * Ff * uc[R][d];
                sum[R][d] += RealType(0.5) * Ff * uc[L][d];
            }
    }
#pragma unroll
    for (int c = 0; c < N; ++c)
#pragma unroll
        for (int d = 0; d < 3; ++d)
            if (d < comps) atomicAdd(&adv.c[d][n[c]], sum[c][d]);
}

// D^T p, the transpose of the scatter above: (p_L - p_R) / 2 A_f to both ends of the face, summed per
// corner in registers first: on a hex 8 atomic additions per component instead of 24.
template<typename KeyType, typename RealType, class ElementTag>
__global__ void nsDivergenceTransposeKernel(Elements<KeyType, NsElement<ElementTag>::nodes> hex,
                                            Components<const RealType*> area, int comps, const RealType* p,
                                            Components<RealType*> g)
{
    using E         = NsElement<ElementTag>;
    constexpr int N = E::nodes, F = E::faces;
    size_t k = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (k >= hex.count) return;
    size_t e = hex.first + k;
    KeyType n[N];
    RealType pc[N];
    for (int c = 0; c < N; ++c)
    {
        n[c]  = hex.node[c][e];
        pc[c] = p[n[c]];
    }
    // fixed bounds and constexpr corner indices keep sum in registers
    RealType sum[N][3] = {};
#pragma unroll
    for (int ip = 0; ip < F; ++ip)
    {
        const int L = E::left(ip), R = E::right(ip);
        size_t f    = nsFace<F>(k, ip, hex.count);
        RealType dp = RealType(0.5) * (pc[L] - pc[R]);
#pragma unroll
        for (int d = 0; d < 3; ++d)
            if (d < comps)
            {
                RealType term = dp * area.c[d][f];
                sum[L][d] += term;
                sum[R][d] += term;
            }
    }
#pragma unroll
    for (int c = 0; c < N; ++c)
#pragma unroll
        for (int d = 0; d < 3; ++d)
            if (d < comps) atomicAdd(&g.c[d][n[c]], sum[c][d]);
}

// ---------------------------------------------------------------------------
// Split faces. The local elements with a split face are listed once; piece j of
// list entry i (in the order of the mask bits, then q) is entry start[i] + j of
// the piece arrays. A piece is a face from coarse corner a to a fine node that
// hangs on corners of the same element: its far end reads and adds with the
// hanging weights, as P and P^T would. These kernels run only on hanging meshes.
// ---------------------------------------------------------------------------

struct NsPieces
{
    const int* elem;      // local index k of each listed element
    const uint8_t* mask;  // its split faces
    const int* start;     // its first piece
    size_t count;         // listed elements
};

template<class E, class Fn>
__device__ inline void nsForPieces(unsigned mask, int first, Fn&& f)
{
    int j = first;
    for (int b = 0; b < E::sides; ++b)
        if (mask >> b & 1u)
            for (int q = 0; q < E::piecesPerSide; ++q, ++j)
                f(j, E::pieceNodes(b, q), b, q);
}

template<typename KeyType, int N>
__device__ inline void nsNodes(const Elements<KeyType, N>& hex, size_t e, KeyType n[N])
{
    for (int c = 0; c < N; ++c)
        n[c] = hex.node[c][e];
}

// Value at the fine end of a piece: sum of w q over its parents.
template<typename KeyType, typename RealType>
__device__ inline double nsFineValue(const cvfem_hex::PieceNodes& P, const KeyType* n, const RealType* q)
{
    double v = 0;
    for (int k = 0; k < P.n; ++k)
        v += P.w * q[n[P.parent[k]]];
    return v;
}

// Area vector (out of the element, a to the fine node) and the weights (grad N_m . A) of every piece.
template<typename KeyType, typename RealType, class ElementTag>
__global__ void nsPieceGeometryKernel(Elements<KeyType, NsElement<ElementTag>::nodes> hex, const RealType* x,
                                      const RealType* y, const RealType* z, NsPieces pieces,
                                      Components<RealType*> area, RealType* weight)
{
    using E         = NsElement<ElementTag>;
    constexpr int N = E::nodes;
    size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= pieces.count) return;
    KeyType n[N];
    double corner[N][3];
    nsCorners(hex, hex.first + pieces.elem[i], x, y, z, n, corner);
    nsForPieces<E>(pieces.mask[i], pieces.start[i], [&](int j, const cvfem_hex::PieceNodes&, int b, int q) {
        double A[3], w[N];
        E::pieceGeometry(corner, b, q, A, w);
        for (int d = 0; d < 3; ++d)
            area.c[d][j] = RealType(A[d]);
        for (int m = 0; m < N; ++m)
            weight[size_t(j) * N + m] = RealType(w[m]);
    });
}

// The stabilized flux of every piece, as nsFaceFluxKernel.
template<typename KeyType, typename RealType, class ElementTag>
__global__ void nsPieceFluxKernel(Elements<KeyType, NsElement<ElementTag>::nodes> hex, NsPieces pieces,
                                  Components<const RealType*> area, const RealType* weight, int comps,
                                  Components<const RealType*> u, const RealType* p, Components<const RealType*> g,
                                  RealType h, RealType* flux)
{
    using E         = NsElement<ElementTag>;
    constexpr int N = E::nodes;
    size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= pieces.count) return;
    KeyType n[N];
    nsNodes(hex, hex.first + pieces.elem[i], n);
    nsForPieces<E>(pieces.mask[i], pieces.start[i], [&](int j, const cvfem_hex::PieceNodes& P, int, int) {
        double average = 0, nodal = 0, compact = 0;
        for (int d = 0; d < comps; ++d)
        {
            average += 0.5 * (u.c[d][n[P.a]] + nsFineValue(P, n, u.c[d])) * area.c[d][j];
            nodal += 0.5 * (g.c[d][n[P.a]] + nsFineValue(P, n, g.c[d])) * area.c[d][j];
        }
        for (int m = 0; m < N; ++m)
            compact += weight[size_t(j) * N + m] * p[n[m]];
        flux[j] = RealType(average - h * (compact + nodal));
    });
}

// flux_j += c (grad phi . A)_j
template<typename KeyType, typename RealType, class ElementTag>
__global__ void nsPieceGradientKernel(Elements<KeyType, NsElement<ElementTag>::nodes> hex, NsPieces pieces,
                                      const RealType* weight, const RealType* phi, RealType c, RealType* flux)
{
    using E         = NsElement<ElementTag>;
    constexpr int N = E::nodes;
    size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= pieces.count) return;
    KeyType n[N];
    nsNodes(hex, hex.first + pieces.elem[i], n);
    nsForPieces<E>(pieces.mask[i], pieces.start[i], [&](int j, const cvfem_hex::PieceNodes&, int, int) {
        double gradient = 0;
        for (int m = 0; m < N; ++m)
            gradient += weight[size_t(j) * N + m] * phi[n[m]];
        flux[j] += RealType(c * gradient);
    });
}

// D_F of the piece fluxes: out of a, into the fine node's parents.
template<typename KeyType, typename RealType, class ElementTag>
__global__ void nsPieceDivergenceKernel(Elements<KeyType, NsElement<ElementTag>::nodes> hex, NsPieces pieces,
                                        const RealType* flux, RealType* div)
{
    using E         = NsElement<ElementTag>;
    constexpr int N = E::nodes;
    size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= pieces.count) return;
    KeyType n[N];
    nsNodes(hex, hex.first + pieces.elem[i], n);
    nsForPieces<E>(pieces.mask[i], pieces.start[i], [&](int j, const cvfem_hex::PieceNodes& P, int, int) {
        RealType F = flux[j];
        atomicAdd(&div[n[P.a]], F);
        for (int k = 0; k < P.n; ++k)
            atomicAdd(&div[n[P.parent[k]]], RealType(-P.w) * F);
    });
}

// Skew-symmetric advection by the piece fluxes, as nsAdvectionKernel.
template<typename KeyType, typename RealType, class ElementTag>
__global__ void nsPieceAdvectionKernel(Elements<KeyType, NsElement<ElementTag>::nodes> hex, NsPieces pieces,
                                       const RealType* flux, int comps, Components<const RealType*> u,
                                       Components<RealType*> adv)
{
    using E         = NsElement<ElementTag>;
    constexpr int N = E::nodes;
    size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= pieces.count) return;
    KeyType n[N];
    nsNodes(hex, hex.first + pieces.elem[i], n);
    nsForPieces<E>(pieces.mask[i], pieces.start[i], [&](int j, const cvfem_hex::PieceNodes& P, int, int) {
        RealType F = flux[j];
        for (int d = 0; d < comps; ++d)
        {
            atomicAdd(&adv.c[d][n[P.a]], RealType(-0.5 * F * nsFineValue(P, n, u.c[d])));
            RealType toFine = RealType(0.5) * F * u.c[d][n[P.a]];
            for (int k = 0; k < P.n; ++k)
                atomicAdd(&adv.c[d][n[P.parent[k]]], RealType(P.w) * toFine);
        }
    });
}

// D^T p of the pieces, as nsDivergenceTransposeKernel.
template<typename KeyType, typename RealType, class ElementTag>
__global__ void nsPieceDivergenceTransposeKernel(Elements<KeyType, NsElement<ElementTag>::nodes> hex,
                                                 NsPieces pieces, Components<const RealType*> area, int comps,
                                                 const RealType* p, Components<RealType*> g)
{
    using E         = NsElement<ElementTag>;
    constexpr int N = E::nodes;
    size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= pieces.count) return;
    KeyType n[N];
    nsNodes(hex, hex.first + pieces.elem[i], n);
    nsForPieces<E>(pieces.mask[i], pieces.start[i], [&](int j, const cvfem_hex::PieceNodes& P, int, int) {
        double dp = 0.5 * (p[n[P.a]] - nsFineValue(P, n, p));
        for (int d = 0; d < comps; ++d)
        {
            RealType term = RealType(dp * area.c[d][j]);
            atomicAdd(&g.c[d][n[P.a]], term);
            for (int k = 0; k < P.n; ++k)
                atomicAdd(&g.c[d][n[P.parent[k]]], RealType(P.w) * term);
        }
    });
}

// scale * K of the pieces added into the local slot CSR (rows a and the fine node's parents).
template<typename KeyType, typename RealType, class ElementTag>
__global__ void nsPieceLaplacianCsrKernel(Elements<KeyType, NsElement<ElementTag>::nodes> hex, NsPieces pieces,
                                          const RealType* weight, RealType scale, const int* rowPtr, const int* cols,
                                          RealType* values)
{
    using E         = NsElement<ElementTag>;
    constexpr int N = E::nodes;
    size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= pieces.count) return;
    KeyType n[N];
    nsNodes(hex, hex.first + pieces.elem[i], n);
    nsForPieces<E>(pieces.mask[i], pieces.start[i], [&](int j, const cvfem_hex::PieceNodes& P, int, int) {
        for (int m = 0; m < N; ++m)
        {
            RealType v = scale * weight[size_t(j) * N + m];
            KeyType r  = n[P.a];
            atomicAdd(&values[nsFindColumn(cols, rowPtr[r], rowPtr[r + 1], int(n[m]))], -v);
            for (int k = 0; k < P.n; ++k)
            {
                r = n[P.parent[k]];
                atomicAdd(&values[nsFindColumn(cols, rowPtr[r], rowPtr[r + 1], int(n[m]))], RealType(P.w) * v);
            }
        }
    });
}

// + c M on the diagonal of the DOF slots: the lumped mass P^T V of the tied unknowns.
template<typename RealType>
__global__ void nsDofMassDiagonalKernel(size_t n, const uint8_t* isDof, const RealType* massDof, RealType c,
                                        const int* rowPtr, const int* cols, RealType* values)
{
    size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= n || !isDof[i]) return;
    values[nsFindColumn(cols, rowPtr[i], rowPtr[i + 1], int(i))] += c * massDof[i];
}

// The prescribed value at the fixed DOF slots, 0 elsewhere.
template<typename RealType>
__global__ void nsFixedTargetKernel(size_t n, const uint8_t* isDof, const uint8_t* fixed, const RealType* target,
                                    RealType* t)
{
    size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i < n) t[i] = isDof[i] && fixed[i] ? target[i] : RealType(0);
}

// Flux out through the opening faces of node i: the prescribed velocity where
// it is fixed (inflow), the computed one elsewhere (outflow).
template<typename RealType>
__device__ inline RealType nsOpeningFlux(size_t i, int comps, Components<const RealType*> area, const uint8_t* fixed,
                                         Components<const RealType*> target, Components<const RealType*> u)
{
    RealType flux = 0;
    for (int d = 0; d < comps; ++d)
        flux += area.c[d][i] * (fixed[i] ? target.c[d][i] : u.c[d][i]);
    return flux;
}

template<typename RealType>
__global__ void nsAddOpeningFluxKernel(size_t n, const uint8_t* isDof, int comps, Components<const RealType*> area,
                                       const uint8_t* fixed, Components<const RealType*> target,
                                       Components<const RealType*> u, RealType* div)
{
    size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i < n && isDof[i]) div[i] += nsOpeningFlux(i, comps, area, fixed, target, u);
}

// The skew form of an opening face with flux m is -m q / 2 at its node.
template<typename RealType>
__global__ void nsOpeningAdvectionKernel(size_t n, const uint8_t* isDof, int comps, Components<const RealType*> area,
                                         const uint8_t* fixed, Components<const RealType*> target,
                                         Components<const RealType*> u, Components<RealType*> adv)
{
    size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= n || !isDof[i]) return;
    RealType m = nsOpeningFlux(i, comps, area, fixed, target, u);
    for (int d = 0; d < comps; ++d)
        adv.c[d][i] -= RealType(0.5) * u.c[d][i] * m;
}

// g = Q M^-1 g at the DOF slots, 0 elsewhere. withQ == false keeps fixed nodes (gradients for output).
template<typename RealType>
__global__ void nsInverseMassKernel(size_t n, const uint8_t* isDof, const uint8_t* fixed, int withQ,
                                    const RealType* massDof, int comps, Components<RealType*> g)
{
    size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= n) return;
    bool keep  = isDof[i] && !(withQ && fixed[i]);
    RealType s = keep ? RealType(1) / massDof[i] : RealType(0);
    for (int d = 0; d < comps; ++d)
        g.c[d][i] = keep ? g.c[d][i] * s : RealType(0);
}

// u* from u^n (and u^{n-1} for BDF2), the advection a = N(u^n) (extrapolated to
// 2 a - a_prev for BDF2), and g = Q M^-1 D^T p^n ~ -grad p^n.
template<typename RealType>
__global__ void nsPredictorKernel(size_t n, const uint8_t* isDof, const uint8_t* fixed, int bdf2, RealType dt,
                                  RealType invRho, const RealType* massDof, int comps,
                                  Components<const RealType*> target, Components<const RealType*> u,
                                  Components<const RealType*> um1, Components<const RealType*> adv,
                                  Components<const RealType*> advm1, Components<const RealType*> g,
                                  Components<RealType*> out)
{
    size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= n || !isDof[i]) return;
    RealType V = massDof[i];
    for (int d = 0; d < comps; ++d)
    {
        if (fixed[i]) out.c[d][i] = target.c[d][i];
        else if (bdf2)
        {
            RealType c = RealType(2) * dt / RealType(3);
            out.c[d][i] = RealType(4) / RealType(3) * u.c[d][i] - RealType(1) / RealType(3) * um1.c[d][i] +
                          c * ((RealType(2) * adv.c[d][i] - advm1.c[d][i]) / V + invRho * g.c[d][i]);
        }
        else out.c[d][i] = u.c[d][i] + dt * adv.c[d][i] / V + dt * invRho * g.c[d][i];
    }
}

// Right-hand side M q* / dtEff + lift and initial guess q* of one velocity
// component, per DOF. A fixed DOF has an identity row: its right-hand side is
// the prescribed value.
template<typename RealType>
__global__ void nsViscousRhsKernel(size_t n, const uint8_t* isDof, const int* dofIndex, const uint8_t* fixed,
                                   const RealType* massDof, RealType invDt, const RealType* qStar,
                                   const RealType* lift, const RealType* target, RealType* rhs, RealType* x)
{
    size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= n || !isDof[i]) return;
    int dof  = dofIndex[i];
    rhs[dof] = fixed[i] ? target[i] : massDof[i] * invDt * qStar[i] + lift[i];
    x[dof]   = qStar[i];
}

// K phi = -(rho / dtEff) (D F** + openings) per DOF; a p = 0 row is an identity row with value 0.
template<typename RealType>
__global__ void nsPressureRhsKernel(size_t n, const uint8_t* isDof, const int* dofIndex, const uint8_t* pressureFixed,
                                    RealType coef, const RealType* div, RealType* rhs)
{
    size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i < n && isDof[i]) rhs[dofIndex[i]] = pressureFixed[i] ? RealType(0) : -coef * div[i];
}

template<typename RealType>
__global__ void nsFromDofKernel(size_t n, const uint8_t* isDof, const int* dofIndex, const RealType* x, RealType* q)
{
    size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i < n && isDof[i]) q[i] = x[dofIndex[i]];
}

// u = u** + s g where free, the prescribed velocity where fixed, and p += phi.
template<typename RealType>
__global__ void nsCorrectorKernel(size_t n, const uint8_t* isDof, const uint8_t* fixed, RealType s, int comps,
                                  Components<const RealType*> target, Components<const RealType*> uss,
                                  Components<const RealType*> g, const RealType* phi, Components<RealType*> u,
                                  RealType* p)
{
    size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= n || !isDof[i]) return;
    for (int d = 0; d < comps; ++d)
        u.c[d][i] = fixed[i] ? target.c[d][i] : uss.c[d][i] + s * g.c[d][i];
    p[i] += phi[i];
}

template<typename RealType>
__global__ void nsApplyTargetKernel(size_t n, const uint8_t* fixed, int comps, Components<const RealType*> target,
                                    Components<RealType*> u)
{
    size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= n || !fixed[i]) return;
    for (int d = 0; d < comps; ++d)
        u.c[d][i] = target.c[d][i];
}

// ---------------------------------------------------------------------------
// Functors for thrust. They live at namespace scope: nvcc rejects private
// class members as template arguments of the kernels thrust instantiates.
// ---------------------------------------------------------------------------

template<typename RealType>
struct NsScaleBy
{
    RealType s;
    __device__ RealType operator()(RealType a) const { return a * s; }
};

struct NsToInt
{
    __device__ int operator()(uint8_t b) const { return b; }
};

struct NsHasSplitFace
{
    const uint8_t* split;
    size_t first;
    __device__ bool operator()(int k) const { return split[first + k] != 0; }
};

struct NsSplitMaskOf
{
    const uint8_t* split;
    size_t first;
    __device__ uint8_t operator()(int k) const { return split[first + k]; }
};

template<int PiecesPerSide>
struct NsPiecesOf
{
    __device__ int operator()(uint8_t mask) const { return PiecesPerSide * PopCount{}(mask); }
};

template<typename RealType>
struct NsFlagToReal
{
    __device__ RealType operator()(uint8_t b) const { return b ? RealType(1) : RealType(0); }
};

// A slot the exchanges keep current whose DOF id never arrived.
template<typename RealType>
struct NsSyncedWithoutId
{
    const uint8_t* synced;
    const RealType* gid;
    __device__ bool operator()(size_t i) const { return synced[i] && gid[i] < 0; }
};

template<typename RealType>
struct NsFlaggedDof
{
    const uint8_t* isDof;
    const uint8_t* flag;
    __device__ bool operator()(size_t i) const { return isDof[i] && flag[i]; }
};

template<typename RealType>
struct NsMassNormTerm
{
    const uint8_t* isDof;
    const RealType* mass;
    const RealType* q;
    __device__ double operator()(size_t i) const { return isDof[i] ? double(mass[i]) * q[i] * q[i] : 0.0; }
};

template<typename RealType>
struct NsKineticTerm
{
    const uint8_t* isDof;
    const RealType* mass;
    int comps;
    Components<const RealType*> u;
    __device__ double operator()(size_t i) const
    {
        if (!isDof[i]) return 0.0;
        double s = 0;
        for (int d = 0; d < comps; ++d)
            s += double(u.c[d][i]) * u.c[d][i];
        return 0.5 * mass[i] * s;
    }
};

// |D_F F + openings| / M where the projection enforces continuity: DOFs without p = 0.
template<typename RealType>
struct NsContinuityTerm
{
    const uint8_t* isDof;
    const uint8_t* pressureFixed;
    const RealType* mass;
    const RealType* div;
    __device__ double operator()(size_t i) const
    {
        return isDof[i] && !pressureFixed[i] ? fabs(double(div[i]) / mass[i]) : 0.0;
    }
};

// (|assembled - matrix-free|, |matrix-free|) per DOF without p = 0.
template<typename RealType>
struct NsOperatorDifference
{
    const uint8_t* isDof;
    const uint8_t* pressureFixed;
    const int* dofIndex;
    const RealType* matFree;
    const RealType* assembled;
    __device__ thrust::tuple<double, double> operator()(size_t i) const
    {
        if (!isDof[i] || pressureFixed[i]) return thrust::make_tuple(0.0, 0.0);
        double ref = matFree[i];
        return thrust::make_tuple(fabs(assembled[dofIndex[i]] - ref), fabs(ref));
    }
};

template<typename RealType>
struct NsDotTerm
{
    const RealType *a, *b;
    __device__ double operator()(size_t i) const { return double(a[i]) * b[i]; }
};

struct NsMaxPair
{
    __device__ thrust::tuple<double, double> operator()(const thrust::tuple<double, double>& a,
                                                        const thrust::tuple<double, double>& b) const
    {
        return thrust::make_tuple(fmax(thrust::get<0>(a), thrust::get<0>(b)),
                                  fmax(thrust::get<1>(a), thrust::get<1>(b)));
    }
};

// (max |a_ij - a_ji|, max |a_ij|) over row i of the local slot CSR. PCG assumes a symmetric
// matrix; the CVFEM Laplacian is symmetric on box-shaped hexes but not on distorted ones.
struct NsRowAsymmetry
{
    const int* rowPtr;
    const int* cols;
    const HYPRE_Complex* values;
    __device__ thrust::tuple<double, double> operator()(size_t i) const
    {
        double diff = 0, mag = 0;
        for (int k = rowPtr[i]; k < rowPtr[i + 1]; ++k)
        {
            int j    = cols[k];
            int pos  = nsFindColumn(cols, rowPtr[j], rowPtr[j + 1], int(i));
            double t = (pos < rowPtr[j + 1] && cols[pos] == int(i)) ? double(values[pos]) : 0.0;
            diff     = fmax(diff, fabs(double(values[k]) - t));
            mag      = fmax(mag, fabs(double(values[k])));
        }
        return thrust::make_tuple(diff, mag);
    }
};

// Sums of the projection check, see NavierStokes::projectionReport.
struct NsProjectionSums
{
    double sum[7]{};
    double max[2]{};
    __host__ __device__ NsProjectionSums operator+(const NsProjectionSums& o) const
    {
        NsProjectionSums r;
        for (int k = 0; k < 7; ++k)
            r.sum[k] = sum[k] + o.sum[k];
        for (int k = 0; k < 2; ++k)
            r.max[k] = max[k] > o.max[k] ? max[k] : o.max[k];
        return r;
    }
};

template<typename RealType>
struct NsProjectionTerm
{
    const uint8_t* isDof;
    const uint8_t* pressureFixed;
    const uint8_t* fixed;
    const RealType* mass;
    const RealType* before; // D_F F** + openings
    const RealType* after;  // D_F F + openings
    const RealType* action; // K phi
    int comps;
    Components<const RealType*> area;
    Components<const RealType*> target;
    Components<const RealType*> u;
    RealType h; // dtEff / rho

    __device__ NsProjectionSums operator()(size_t i) const
    {
        NsProjectionSums s;
        if (!isDof[i]) return s;
        double V = mass[i], a = after[i], b = before[i], ap = action[i];
        if (!(V > 0) || !isfinite(V) || !isfinite(a) || !isfinite(b) || !isfinite(ap))
        {
            s.max[1] = 1;
            return s;
        }
        if (!pressureFixed[i])
        {
            double error = a - b - double(h) * ap;
            s.sum[0]     = b * b / V;
            s.sum[1]     = a * a / V;
            s.sum[2]     = error * error / V;
            s.sum[3]     = V;
            s.max[0]     = fabs(a) / V;
        }
        double flux = 0;
        for (int d = 0; d < comps; ++d)
            flux += double(area.c[d][i]) * (fixed[i] ? target.c[d][i] : u.c[d][i]);
        (fixed[i] ? s.sum[4] : s.sum[5]) = flux;
        s.sum[6] = a;
        return s;
    }
};

template<typename KeyType, typename RealType, class ElementTag = HexTag>
class NavierStokes
{
    static_assert(std::is_same_v<RealType, HYPRE_Complex>, "Hypre is built for another floating point type");
    using Element                 = NsElement<ElementTag>;
    static constexpr int N        = Element::nodes;
    static constexpr int numFaces = Element::faces;

public:
    using Domain = ElementDomain<ElementTag, RealType, KeyType, cstone::execution::Gpu>;
    using Vector = cstone::DeviceVector<RealType>;
    using Space   = DofSpace<KeyType, RealType, Domain>;
    using Map     = PeriodicMap<KeyType, RealType>;
    using Hanging = HangingNodes<KeyType, RealType>;

    struct Params
    {
        RealType rho       = 1;
        RealType nu        = RealType(0.01);
        RealType dt        = RealType(0.01);
        bool planar        = false; // flow in x-y on one layer of elements: w = 0, two unknowns per node
        bool bdf2          = true;
        RealType tolerance = RealType(1e-10); // relative PCG tolerance of both solves
        int maxIter        = 1000;
        int blockSize      = 256;
        bool splitFaces    = true; // on a hanging mesh, the flux pieces of the split faces (off: diagnostics)
    };

    // Milliseconds per stage, summed over the steps, and the summed AMG-PCG iterations.
    struct Timing
    {
        double predictor = 0, viscous = 0, pressure = 0, corrector = 0;
        double hypre = 0; // inside the Hypre solves, part of viscous and pressure
        long velocityIterations = 0, pressureIterations = 0;
    };

    // The last projection, checked. continuity = D_F F + openings per unit volume.
    struct ProjectionReport
    {
        double identity;        // |D_F F - D_F F** - h K phi| / |D_F F**|, at the solver tolerance
        double identityRms;     // the same, per unit volume
        double continuityRms;   // RMS of continuity over the rows the projection enforces
        double continuityMax;   // its maximum
        double inflow;          // flux through openings with prescribed velocity
        double outflow;         // flux through openings with computed velocity
        double balance;         // |inflow + outflow| / |inflow|
        double balanceIdentity; // total continuity against inflow + outflow
        bool finite;
    };

    // State per node slot. w stays 0 in planar mode.
    Vector u, v, w, p;

    // rule(x, y, z) gives the NodeCondition of every node; openings are the
    // inlets and outlets; periodic pairs the periodic nodes (nullptr: none);
    // hanging: the hanging nodes of a red-refined mesh, built on the same domain
    // (nullptr: a conforming mesh). Not periodic and hanging together, nor planar
    // and hanging.
    template<class Rule>
    NavierStokes(Domain& domain, const Params& params, Rule rule, const std::vector<Opening<RealType>>& openings,
                 const Map* periodic = nullptr, const Hanging* hanging = nullptr)
        : domain_(domain)
        , prm_(params)
        , n_(domain.getNodeCount())
        , rank_(domain.rank())
        , comps_(params.planar ? 2 : 3)
        , hanging_(hanging != nullptr)
        , gmres_(hanging_ && !std::is_same_v<ElementTag, TetTag>)
        , space_(domain, periodic, hanging, params.blockSize)
    {
        if (hanging_ && (periodic || prm_.planar))
        {
            if (rank_ == 0) std::cerr << "NavierStokes: hanging nodes work on non-periodic 3D meshes only\n";
            MPI_Abort(MPI_COMM_WORLD, 1);
        }
        // Validated on tets: the 3D walled box with and without hanging nodes. Planar flow needs one layer of
        // hexes, and periodic tets are untested.
        if (std::is_same_v<ElementTag, TetTag> && (periodic || prm_.planar))
        {
            if (rank_ == 0) std::cerr << "NavierStokes: tets work on non-periodic 3D meshes only\n";
            MPI_Abort(MPI_COMM_WORLD, 1);
        }
        domain_.cacheNodeCoordinates();
        const auto& conn = domain_.getElementToNodeConnectivity();
        hex_             = {{}, domain_.startIndex(), domain_.localElementCount()};
        [&]<std::size_t... I>(std::index_sequence<I...>) { ((hex_.node[I] = std::get<I>(conn).data()), ...); }
        (std::make_index_sequence<N>{});
        box_ = boundingBox(domain_);

        for (Vector* f :
             {&u, &v, &w, &p, &phi_, &div_, &divStar_, &massLocal_, &massDof_, &gid_, &work_[0], &work_[1], &work_[2]})
            allocate(*f);
        for (int d = 0; d < 3; ++d)
            for (Vector* f : {&um1_[d], &star_[d], &sstar_[d], &adv_[d], &advm1_[d], &g_[d], &target_[d],
                              &openArea_[d], &lift_[d]})
                allocate(*f);
        flux_.resize(numFaces * hex_.count);

        if (prm_.planar) checkPlanarMesh();
        trace("dof space");
        buildGeometry();
        applyConditions(rule);
        numberDofs();
        buildOpenings(openings);
        buildPattern();
        buildViscousSolvers();
        buildPressureSolver();
        trace("ready");
    }

    // After setting u, v, w, p: prescribed velocities, periodic copies and ghosts,
    // and the face fluxes of u; the next step is BDF1.
    void start()
    {
        nsApplyTargetKernel<RealType><<<grid(), bs()>>>(n_, fixed_.data(), comps_, cview(target_), view(vel()));
        cudaCheckError();
        for (Vector* q : velocity())
            space_.prolong(*q);
        space_.prolong(p);
        if (hex_.count > 0)
            nsFaceFluxKernel<KeyType, RealType, ElementTag><<<elemGrid(), bs()>>>(hex_, x(), y(), z(), cview(area_), comps_,
                                                                      cview(vel()), p.data(), cview(g_), RealType(0),
                                                                      flux_.data());
        cudaCheckError();
        pieceFlux(cview(vel()), RealType(0));
        steps_ = 0;
    }

    // One time step. Returns false (on every rank) if a linear solve did not converge.
    bool step()
    {
        const bool bdf2 = prm_.bdf2 && steps_ > 0;
        StageClock clock;
        predict(bdf2);
        timing_.predictor += clock.lap();
        if (!solveViscous(bdf2)) return false;
        timing_.viscous += clock.lap();
        if (!project(bdf2)) return false;
        timing_.pressure += clock.lap();
        correct(bdf2);
        timing_.corrector += clock.lap();
        lastBdf2_ = bdf2;
        ++steps_;
        return true;
    }

    // ||q||_M = sqrt(sum_i M_i q_i^2) over the DOFs.
    double norm(const Vector& q) const
    {
        return std::sqrt(dofSum(NsMassNormTerm<RealType>{space_.isDof(), massDof_.data(), q.data()}));
    }

    double kineticEnergy() const
    {
        return dofSum(NsKineticTerm<RealType>{space_.isDof(), massDof_.data(), comps_, cview(vel())});
    }

    // max |D_F F + openings| / M over the rows the projection enforces.
    double maxContinuity()
    {
        fluxDivergence(div_, vel());
        double local = mars::transformReduce(
            thrust::counting_iterator<size_t>(0), thrust::counting_iterator<size_t>(n_),
            NsContinuityTerm<RealType>{space_.isDof(), pressureFixed_.data(), massDof_.data(), div_.data()}, 0.0,
            thrust::maximum<double>());
        double global = 0;
        MPI_Allreduce(&local, &global, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
        return global;
    }

    // Checks the last step: the corrected fluxes must satisfy
    // D_F F = D_F F** + h K phi (h = dtEff / rho) with the matrix the pressure solve inverted.
    ProjectionReport projectionReport()
    {
        Vector& after  = work_[1];
        Vector& action = work_[2];
        fluxDivergence(after, vel());
        applyLaplacian(phi_, action);
        const RealType dtEff = lastBdf2_ ? RealType(2) * prm_.dt / RealType(3) : prm_.dt;
        NsProjectionTerm<RealType> term{space_.isDof(),   pressureFixed_.data(), fixed_.data(),
                                        massDof_.data(),  divStar_.data(),       after.data(),
                                        action.data(),    comps_,                cview(openArea_),
                                        cview(target_),   cview(vel()),          dtEff / prm_.rho};
        NsProjectionSums local = mars::transformReduce(
            thrust::counting_iterator<size_t>(0), thrust::counting_iterator<size_t>(n_), term,
            NsProjectionSums{}, thrust::plus<NsProjectionSums>());
        NsProjectionSums g;
        MPI_Allreduce(local.sum, g.sum, 7, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
        MPI_Allreduce(local.max, g.max, 2, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);

        ProjectionReport r;
        double scale      = std::max(g.sum[0], 1e-60);
        double volume     = std::max(g.sum[3], 1e-60);
        r.identity        = std::sqrt(g.sum[2] / scale);
        r.identityRms     = std::sqrt(g.sum[2] / volume);
        r.continuityRms   = std::sqrt(g.sum[1] / volume);
        r.continuityMax   = g.max[0];
        r.inflow          = g.sum[4];
        r.outflow         = g.sum[5];
        r.balance         = std::abs(g.sum[4] + g.sum[5]) / std::max(std::abs(g.sum[4]), 1e-30);
        r.balanceIdentity = std::abs(g.sum[6] - g.sum[4] - g.sum[5]) /
                            std::max(std::abs(g.sum[4]) + std::abs(g.sum[5]), 1e-30);
        r.finite          = g.max[1] == 0 && std::isfinite(r.identity) && std::isfinite(r.continuityRms);
        return r;
    }

    // grad q per node slot (for output, e.g. vorticity). q must be current on every slot.
    void gradient(const Vector& q, Vector& gx, Vector& gy, Vector& gz)
    {
        gradientOf(q, false);
        Vector* out[3] = {&gx, &gy, &gz};
        for (int d = 0; d < 3; ++d)
        {
            allocate(*out[d]);
            if (d < comps_)
                thrust::transform(thrust::device, g_[d].data(), g_[d].data() + n_, out[d]->data(),
                                  NsScaleBy<RealType>{RealType(-1)});
            space_.prolong(*out[d]);
        }
    }

    // A body force per unit mass, f per node slot (set on the slots of the own elements). Its integral
    // P^T (V f) joins the advection in every predictor.
    void setBodyForce(const Vector& fx, const Vector& fy, const Vector& fz)
    {
        const Vector* f[3] = {&fx, &fy, &fz};
        for (int d = 0; d < comps_; ++d)
        {
            allocate(source_[d]);
            thrust::transform(thrust::device, f[d]->data(), f[d]->data() + n_, massLocal_.data(), source_[d].data(),
                              thrust::multiplies<RealType>());
        }
        space_.restrict(fieldsOf(source_).data(), comps_);
        hasForce_ = true;
    }

    // Split faces of the local elements with flux pieces (0 on a conforming mesh).
    long long splitFaces() const { return numPieces_ / Element::piecesPerSide; }

    const Vector& mass() const { return massDof_; } // lumped mass of each DOF, on every copy
    const Space& space() const { return space_; }
    const Box<RealType>& box() const { return box_; }
    const Timing& timing() const { return timing_; }
    void resetTiming()
    {
        timing_ = {};
        space_.resetExchangeStats();
    }

    // Stage times of the slowest rank over the steps since the last resetTiming (collective).
    void printTiming(long steps) const
    {
        steps         = std::max(steps, 1L);
        const auto& t  = timing_;
        const auto& ex = space_.exchangeStats();
        double stages  = t.predictor + t.viscous + t.pressure + t.corrector;
        double local[8] = {t.predictor, t.viscous, t.pressure, t.corrector, t.hypre, stages - t.hypre, ex.ms, ex.mpiMs};
        double slowest[8];
        MPI_Allreduce(local, slowest, 8, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
        int ranks = 1;
        MPI_Comm_size(MPI_COMM_WORLD, &ranks);
        // MARS_EXCHANGE_PROFILE: the exchange time split into the wait for the last rank to arrive and
        // the transfer, the mean and the slowest rank, and where the peers run.
        double profMax[7] = {}, profSum[7] = {};
        if (space_.profiling())
        {
            const auto sh     = space_.exchangeShape();
            const double v[7] = {ex.waitMs / steps, ex.mpiMs / steps,       ex.ms / steps,
                                 double(sh.peers),  double(sh.peersOnNode), double(sh.sendValues),
                                 double(sh.sendValuesOffNode)};
            MPI_Allreduce(v, profMax, 7, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
            MPI_Allreduce(v, profSum, 7, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
        }
        if (rank_ != 0) return;
        double total = slowest[0] + slowest[1] + slowest[2] + slowest[3];
        long long n  = globalDofs();
        std::cout << std::fixed << std::setprecision(3) << "[timing] ranks=" << ranks << " nodes=" << n
                  << " nodes/rank=" << n / ranks << " steps=" << steps << " ms/step: total=" << total / steps
                  << " predictor=" << slowest[0] / steps << " viscous=" << slowest[1] / steps
                  << " pressure=" << slowest[2] / steps << " corrector=" << slowest[3] / steps
                  << " | pressure_it/step=" << double(timing_.pressureIterations) / steps
                  << " ms/pressure_it="
                  << (timing_.pressureIterations > 0 ? slowest[2] / timing_.pressureIterations : 0.0)
                  << " velocity_it/step=" << double(timing_.velocityIterations) / steps
                  << " | hypre=" << slowest[4] / steps << " mars=" << slowest[5] / steps
                  << " | exchanges/step=" << double(ex.count) / steps << " exchange=" << slowest[6] / steps
                  << " mpi=" << slowest[7] / steps << "\n"
                  << std::defaultfloat;
        if (space_.profiling())
        {
            auto mean = [&](int i) { return profSum[i] / ranks; };
            std::cout << std::fixed << std::setprecision(3) << "[exchange] ms/step mean/slowest rank: wait for peers "
                      << mean(0) << "/" << profMax[0] << " transfer " << mean(1) << "/" << profMax[1]
                      << " pack to wait end " << mean(2) << "/" << profMax[2] << " | per rank mean/max: peers "
                      << mean(3) << "/" << profMax[3] << " on the same node " << mean(4) << "/" << profMax[4]
                      << " values sent per field " << mean(5) << "/" << profMax[5] << " off node "
                      << mean(6) << "/" << profMax[6] << "\n"
                      << std::defaultfloat;
        }
    }

    // MARS_EXCHANGE_BENCH: the step's exchanges (one field, velocity and pressure, the two velocity
    // scatters added back) reps times each, back to back after a barrier. Prints min, median and max
    // over the repetitions of the slowest rank's time, and the median of the mean over ranks. Collective.
    void benchmarkExchanges(int reps)
    {
        if (reps <= 0) return;
        std::vector<Vector> scratch(2 * comps_);
        std::vector<Vector*> fields;
        for (auto& v : scratch)
        {
            allocate(v);
            fields.push_back(&v);
        }
        int ranks = 1;
        MPI_Comm_size(MPI_COMM_WORLD, &ranks);
        struct Case
        {
            const char* name;
            int count;
            bool reverse;
        };
        const Case cases[] = {{"prolong, 1 field", 1, false},
                              {"prolong, velocity and pressure", comps_ + 1, false},
                              {"restrict, 2 x velocity", 2 * comps_, true}};
        for (const Case& c : cases)
        {
            std::vector<double> t = space_.benchmark(fields.data(), c.count, reps, c.reverse);
            std::vector<double> slowest(reps), sum(reps);
            MPI_Allreduce(t.data(), slowest.data(), reps, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
            MPI_Allreduce(t.data(), sum.data(), reps, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
            if (rank_ != 0) continue;
            std::sort(slowest.begin(), slowest.end());
            std::sort(sum.begin(), sum.end());
            std::cout << std::fixed << std::setprecision(3) << "[exchange-bench] " << c.name << ": slowest rank min "
                      << slowest.front() << " median " << slowest[reps / 2] << " max " << slowest.back()
                      << " ms, mean rank median " << sum[reps / 2] / ranks << " ms (" << reps << " repetitions)\n"
                      << std::defaultfloat;
        }
    }
    int velocityIterations(int component) const { return velocityIters_[component]; }
    int pressureIterations() const { return pressureIters_; }
    long long globalDofs() const { return space_.numDofs(); }
    int components() const { return comps_; }

private:
    // MARS_NS_TRACE=1: each setup stage with the smallest free GPU memory over the ranks,
    // flushed, to place a crash or an out-of-memory. Collective.
    void trace(const char* stage) const
    {
        static const bool enabled = std::getenv("MARS_NS_TRACE") != nullptr;
        if (!enabled) return;
        cudaDeviceSynchronize();
        size_t freeBytes = 0, totalBytes = 0;
        cudaMemGetInfo(&freeBytes, &totalBytes);
        double freeGiB = double(freeBytes) / double(1ull << 30), minFree = 0;
        MPI_Allreduce(&freeGiB, &minFree, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
        if (rank_ == 0)
        {
            std::printf("[ns-setup] %s: min free GPU memory %.2f GiB\n", stage, minFree);
            std::fflush(stdout);
        }
    }

    struct StageClock
    {
        double t;
        StageClock()
        {
            cudaDeviceSynchronize();
            t = MPI_Wtime();
        }
        double lap()
        {
            cudaDeviceSynchronize();
            double now = MPI_Wtime(), ms = 1e3 * (now - t);
            t          = now;
            return ms;
        }
    };

    std::array<Vector*, 3> velocity() { return {&u, &v, &w}; }
    Components<RealType*> vel() { return {{u.data(), v.data(), w.data()}}; }
    Components<const RealType*> vel() const { return {{u.data(), v.data(), w.data()}}; }
    static Components<RealType*> view(Components<RealType*> c) { return c; }
    static Components<RealType*> view(Vector (&f)[3]) { return {{f[0].data(), f[1].data(), f[2].data()}}; }
    static Components<const RealType*> cview(const Vector (&f)[3])
    {
        return {{f[0].data(), f[1].data(), f[2].data()}};
    }
    static Components<const RealType*> cview(Components<RealType*> c) { return {{c.c[0], c.c[1], c.c[2]}}; }
    static Components<const RealType*> cview(Components<const RealType*> c) { return c; }
    const RealType* x() const { return domain_.getNodeX().data(); }
    const RealType* y() const { return domain_.getNodeY().data(); }
    const RealType* z() const { return domain_.getNodeZ().data(); }

    // 1. u* from the history, the advection by F^n and the old pressure.
    void predict(bool bdf2)
    {
        scatterGradient(p);
        for (int d = 0; d < comps_; ++d)
            zero(adv_[d]);
        if (hex_.count > 0)
            nsAdvectionKernel<KeyType, RealType, ElementTag>
                <<<elemGrid(), bs()>>>(hex_, flux_.data(), comps_, cview(vel()), view(adv_));
        if (numPieceElems_ > 0)
            nsPieceAdvectionKernel<KeyType, RealType, ElementTag>
                <<<pieceGrid(), bs()>>>(hex_, pieces(), pieceFlux_.data(), comps_, cview(vel()), view(adv_));
        cudaCheckError();
        Vector* scattered[6];
        for (int d = 0; d < comps_; ++d)
        {
            scattered[d]          = &g_[d];
            scattered[comps_ + d] = &adv_[d];
        }
        space_.restrict(scattered, 2 * comps_);
        inverseMass(true);
        nsOpeningAdvectionKernel<RealType><<<grid(), bs()>>>(n_, space_.isDof(), comps_, cview(openArea_),
                                                             fixed_.data(), cview(target_), cview(vel()),
                                                             view(adv_));
        if (hasForce_)
            for (int d = 0; d < comps_; ++d)
                thrust::transform(thrust::device, adv_[d].data(), adv_[d].data() + n_, source_[d].data(),
                                  adv_[d].data(), thrust::plus<RealType>());
        nsPredictorKernel<RealType><<<grid(), bs()>>>(n_, space_.isDof(), fixed_.data(), int(bdf2), prm_.dt,
                                                      RealType(1) / prm_.rho, massDof_.data(), comps_,
                                                      cview(target_), cview(vel()), cview(um1_), cview(adv_),
                                                      cview(advm1_), cview(g_), view(star_));
        cudaCheckError();
        for (int d = 0; d < comps_; ++d)
            adv_[d].swap(advm1_[d]);
    }

    // 2. (M / dtEff + nu K) u** = M u* / dtEff + lift per component, warm-started from u*.
    bool solveViscous(bool bdf2)
    {
        const RealType invDt      = bdf2 ? RealType(3) / (RealType(2) * prm_.dt) : RealType(1) / prm_.dt;
        HypreAmgPcgSolver& solver = bdf2 ? *viscousBdf2_ : *viscousBdf1_;
        for (int d = 0; d < comps_; ++d)
        {
            nsViscousRhsKernel<RealType><<<grid(), bs()>>>(n_, space_.isDof(), dofIndex_.data(), fixed_.data(),
                                                           massDof_.data(), invDt, star_[d].data(), lift_[d].data(),
                                                           target_[d].data(), rhs_.data(), x_.data());
            cudaCheckError();
            StageClock clock;
            velocityIters_[d] = solver.solve(rhs_.data(), x_.data(), true);
            timing_.hypre += clock.lap();
            if (velocityIters_[d] < 0) return failed("velocity", solver);
            timing_.velocityIterations += velocityIters_[d];
            nsFromDofKernel<RealType><<<grid(), bs()>>>(n_, space_.isDof(), dofIndex_.data(), x_.data(),
                                                        sstar_[d].data());
            cudaCheckError();
        }
        space_.prolong(fieldsOf(sstar_).data(), comps_);
        return true;
    }

    // 3. The stabilized fluxes F** of u** and p^n, then K phi = -(rho / dtEff) (D_F F** + openings).
    bool project(bool bdf2)
    {
        const RealType invDt = bdf2 ? RealType(3) / (RealType(2) * prm_.dt) : RealType(1) / prm_.dt;
        // With Q, as in the predictor: u** is prescribed at the fixed nodes and carries no pressure gradient
        // there, so there is none to take back. Without it the tet scheme diverges, and on the hexes of
        // docs/design/cvfem_hanging_ns_ref.py the velocity errors are 1.5 to 1.8 and the pressure errors 2.0
        // to 2.3 times as large.
        gradientOf(p, true);
        space_.prolong(fieldsOf(g_).data(), comps_);
        if (hex_.count > 0)
            nsFaceFluxKernel<KeyType, RealType, ElementTag><<<elemGrid(), bs()>>>(hex_, x(), y(), z(), cview(area_), comps_,
                                                                      cview(sstar_), p.data(), cview(g_),
                                                                      RealType(1) / (prm_.rho * invDt),
                                                                      flux_.data());
        cudaCheckError();
        pieceFlux(cview(sstar_), RealType(1) / (prm_.rho * invDt));
        fluxDivergence(divStar_, view(sstar_));
        nsPressureRhsKernel<RealType><<<grid(), bs()>>>(n_, space_.isDof(), dofIndex_.data(), pressureFixed_.data(),
                                                        prm_.rho * invDt, divStar_.data(), rhs_.data());
        cudaCheckError();
        // MARS_PRESSURE_GUESS: start from the last correction, which changes slowly from step to step.
        if (pressureGuess_)
        {
            nsToDofKernel<RealType><<<grid(), bs()>>>(n_, space_.isDof(), dofIndex_.data(), phi_.data(), x_.data());
            cudaCheckError();
        }
        StageClock clock;
        pressureIters_ = pressure_->solve(rhs_.data(), x_.data(), pressureGuess_);
        timing_.hypre += clock.lap();
        if (pressureIters_ < 0) return failed("pressure", *pressure_);
        timing_.pressureIterations += pressureIters_;
        nsFromDofKernel<RealType><<<grid(), bs()>>>(n_, space_.isDof(), dofIndex_.data(), x_.data(), phi_.data());
        cudaCheckError();
        space_.prolong(phi_);
        return true;
    }

    // 4. F = F** - h (grad phi . A), u = u** - h Q G phi, p += phi. u^n becomes the BDF2 history.
    void correct(bool bdf2)
    {
        const RealType h = (bdf2 ? RealType(2) * prm_.dt / RealType(3) : prm_.dt) / prm_.rho;
        if (hex_.count > 0)
            nsFaceGradientKernel<KeyType, RealType, ElementTag>
                <<<elemGrid(), bs()>>>(hex_, x(), y(), z(), cview(area_), phi_.data(), -h, flux_.data());
        if (numPieceElems_ > 0)
            nsPieceGradientKernel<KeyType, RealType, ElementTag><<<pieceGrid(), bs()>>>(hex_, pieces(), pieceWeight_.data(),
                                                                            phi_.data(), -h, pieceFlux_.data());
        cudaCheckError();
        for (int d = 0; d < comps_; ++d)
            velocity()[d]->swap(um1_[d]);
        gradientOf(phi_, true);
        nsCorrectorKernel<RealType><<<grid(), bs()>>>(n_, space_.isDof(), fixed_.data(), h, comps_, cview(target_),
                                                      cview(sstar_), cview(g_), phi_.data(), vel(), p.data());
        cudaCheckError();
        Vector* fields[4] = {velocity()[0], velocity()[1], velocity()[2], &p};
        fields[comps_]    = &p;
        space_.prolong(fields, comps_ + 1);
    }

    bool failed(const char* system, const HypreAmgPcgSolver& solver) const
    {
        if (rank_ == 0)
            std::cerr << "NavierStokes: the " << system << " solve did not converge: relative residual "
                      << std::scientific << solver.lastRelativeResidual() << std::defaultfloat << " after "
                      << solver.lastIterations() << " iterations\n";
        return false;
    }

    // g = M^-1 D^T q (= -G q, ~ -grad q) at the DOF slots, with Q if withQ. q must be current on every slot.
    void gradientOf(const Vector& q, bool withQ)
    {
        scatterGradient(q);
        space_.restrict(fieldsOf(g_).data(), comps_);
        inverseMass(withQ);
    }

    // g = D^T q over this rank's elements, before restrict.
    void scatterGradient(const Vector& q)
    {
        for (int d = 0; d < comps_; ++d)
            zero(g_[d]);
        if (hex_.count > 0)
            nsDivergenceTransposeKernel<KeyType, RealType, ElementTag>
                <<<elemGrid(), bs()>>>(hex_, cview(area_), comps_, q.data(), view(g_));
        if (numPieceElems_ > 0)
            nsPieceDivergenceTransposeKernel<KeyType, RealType, ElementTag>
                <<<pieceGrid(), bs()>>>(hex_, pieces(), cview(pieceArea_), comps_, q.data(), view(g_));
        cudaCheckError();
    }

    // The stabilized fluxes of the pieces for the velocity field, the current p and g.
    void pieceFlux(Components<const RealType*> velocityField, RealType h)
    {
        if (numPieceElems_ > 0)
            nsPieceFluxKernel<KeyType, RealType, ElementTag><<<pieceGrid(), bs()>>>(hex_, pieces(), cview(pieceArea_),
                                                                        pieceWeight_.data(), comps_, velocityField,
                                                                        p.data(), cview(g_), h, pieceFlux_.data());
        cudaCheckError();
    }

    void inverseMass(bool withQ)
    {
        nsInverseMassKernel<RealType><<<grid(), bs()>>>(n_, space_.isDof(), fixed_.data(), int(withQ),
                                                        massDof_.data(), comps_, view(g_));
        cudaCheckError();
    }

    static std::array<Vector*, 3> fieldsOf(Vector (&c)[3]) { return {&c[0], &c[1], &c[2]}; }

    // out = D_F F + openings at the DOF slots; the outlets carry the nodal velocity.
    void fluxDivergence(Vector& out, Components<RealType*> velocityField)
    {
        zero(out);
        if (hex_.count > 0)
            nsFaceDivergenceKernel<KeyType, RealType, ElementTag><<<elemGrid(), bs()>>>(hex_, flux_.data(), out.data());
        if (numPieceElems_ > 0)
            nsPieceDivergenceKernel<KeyType, RealType, ElementTag>
                <<<pieceGrid(), bs()>>>(hex_, pieces(), pieceFlux_.data(), out.data());
        cudaCheckError();
        space_.restrict(out);
        nsAddOpeningFluxKernel<RealType><<<grid(), bs()>>>(n_, space_.isDof(), comps_, cview(openArea_),
                                                           fixed_.data(), cview(target_), cview(velocityField),
                                                           out.data());
        cudaCheckError();
    }

    // out = K q at the DOF slots, matrix-free: -D_F of the compact face gradients.
    // q must be current on every slot.
    void applyLaplacian(const Vector& q, Vector& out)
    {
        Vector& faces = faceWork_;
        faces.resize(numFaces * hex_.count);
        zero(faces);
        zero(out);
        if (hex_.count > 0)
        {
            nsFaceGradientKernel<KeyType, RealType, ElementTag>
                <<<elemGrid(), bs()>>>(hex_, x(), y(), z(), cview(area_), q.data(), RealType(-1), faces.data());
            nsFaceDivergenceKernel<KeyType, RealType, ElementTag><<<elemGrid(), bs()>>>(hex_, faces.data(), out.data());
        }
        if (numPieceElems_ > 0)
        {
            zero(pieceWork_);
            nsPieceGradientKernel<KeyType, RealType, ElementTag><<<pieceGrid(), bs()>>>(hex_, pieces(), pieceWeight_.data(),
                                                                            q.data(), RealType(-1), pieceWork_.data());
            nsPieceDivergenceKernel<KeyType, RealType, ElementTag>
                <<<pieceGrid(), bs()>>>(hex_, pieces(), pieceWork_.data(), out.data());
        }
        cudaCheckError();
        space_.restrict(out);
    }

    void checkPlanarMesh()
    {
        // One layer of elements between two z planes, so w = 0 and nothing depends on z.
        const RealType eps = RealType(1e-8) * box_.extent();
        long long bad =
            mars::countIf(z(), z() + n_, NsOffPlanes<RealType>{box_.lo[2], box_.hi[2], eps});
        MPI_Allreduce(MPI_IN_PLACE, &bad, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
        if (bad > 0 || !(box_.hi[2] > box_.lo[2]))
        {
            if (rank_ == 0)
                std::cerr << "NavierStokes: planar flow needs one layer of elements between two z planes\n";
            MPI_Abort(MPI_COMM_WORLD, 1);
        }
    }

    // Sub-control face area vectors of the local elements, and the lumped mass:
    // local sub-volumes per slot (for assembly) and the DOF mass on every copy.
    void buildGeometry()
    {
        for (int d = 0; d < 3; ++d)
            area_[d].resize(numFaces * hex_.count);
        if (hex_.count > 0)
        {
            if constexpr (std::is_same_v<ElementTag, TetTag>)
                nsTetAreaKernel<KeyType, RealType><<<elemGrid(), bs()>>>(hex_, x(), y(), z(), view(area_));
            else
            {
                const KeyType* c[8];
                for (int i = 0; i < 8; ++i)
                    c[i] = hex_.node[i] + hex_.first;
                precomputeAreaVectors<KeyType, RealType, nsFaceMajor>(c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7],
                                                                      hex_.count, x(), y(), z(), area_[0].data(),
                                                                      area_[1].data(), area_[2].data());
            }
            cudaCheckError();
            nsMassKernel<KeyType, RealType, ElementTag><<<elemGrid(), bs()>>>(hex_, x(), y(), z(), massLocal_.data());
        }
        cudaCheckError();
        copy(massLocal_, massDof_);
        space_.restrict(massDof_);
        space_.prolong(massDof_);
        if (hanging_ && prm_.splitFaces) buildPieces();
    }

    // The local elements with split faces, their pieces' area vectors and gradient weights.
    void buildPieces()
    {
        thrust::device_vector<uint8_t> split = splitFaceMask(domain_);
        const uint8_t* sp                     = thrust::raw_pointer_cast(split.data());
        pieceElem_.resize(std::max<size_t>(hex_.count, 1));
        numPieceElems_ = hex_.count == 0 ? 0
                                         : size_t(thrust::copy_if(thrust::device, thrust::counting_iterator<int>(0),
                                                                  thrust::counting_iterator<int>(int(hex_.count)),
                                                                  pieceElem_.data(), NsHasSplitFace{sp, hex_.first}) -
                                                  pieceElem_.data());
        pieceMask_.resize(std::max<size_t>(numPieceElems_, 1));
        pieceStart_.resize(numPieceElems_ + 1);
        thrust::transform(thrust::device, pieceElem_.data(), pieceElem_.data() + numPieceElems_, pieceMask_.data(),
                          NsSplitMaskOf{sp, hex_.first});
        thrust::transform(thrust::device, pieceMask_.data(), pieceMask_.data() + numPieceElems_, pieceStart_.data(),
                          NsPiecesOf<Element::piecesPerSide>{});
        cudaMemsetAsync(pieceStart_.data() + numPieceElems_, 0, sizeof(int));
        thrust::exclusive_scan(thrust::device, pieceStart_.data(), pieceStart_.data() + numPieceElems_ + 1,
                               pieceStart_.data());
        numPieces_ = numPieceElems_ == 0 ? 0
                                         : Element::piecesPerSide * mars::transformReduce(pieceMask_.data(),
                                                                      pieceMask_.data() + numPieceElems_, PopCount{},
                                                                      0LL, thrust::plus<long long>());
        const size_t np = std::max<long long>(numPieces_, 1);
        for (int d = 0; d < 3; ++d)
            pieceArea_[d].resize(np);
        pieceWeight_.resize(N * np);
        pieceFlux_.resize(np);
        pieceWork_.resize(np);
        zero(pieceFlux_);
        if (numPieceElems_ > 0)
            nsPieceGeometryKernel<KeyType, RealType, ElementTag><<<pieceGrid(), bs()>>>(hex_, x(), y(), z(), pieces(),
                                                                            view(pieceArea_), pieceWeight_.data());
        cudaCheckError();
    }

    template<class Rule>
    void applyConditions(Rule rule)
    {
        Vector& flags = work_[0];
        nsBoundaryKernel<RealType, Rule>
            <<<grid(), bs()>>>(n_, x(), y(), z(), rule, flags.data(), view(target_));
        cudaCheckError();
        // The DOF slot decides; every copy of the node takes its conditions.
        space_.prolong(flags);
        for (int d = 0; d < 3; ++d)
            space_.prolong(target_[d]);
        fixed_.resize(n_);
        pressureFixed_.resize(n_);
        nsUnpackFlagsKernel<RealType><<<grid(), bs()>>>(n_, flags.data(), fixed_.data(), pressureFixed_.data());
        cudaCheckError();
    }

    // DOF slots get consecutive local indices; rank r owns the global ids
    // [dofStart_, dofStart_ + numOwned_). Every slot learns the global id of its
    // DOF. With no p = 0 anywhere, the DOF with id 0 gets p = 0.
    void numberDofs()
    {
        dofIndex_.resize(n_);
        thrust::transform(thrust::device, space_.isDof(), space_.isDof() + n_, dofIndex_.data(), NsToInt{});
        thrust::exclusive_scan(thrust::device, dofIndex_.data(), dofIndex_.data() + n_, dofIndex_.data());
        numOwned_ = int(mars::count(space_.isDof(), space_.isDof() + n_, uint8_t(1)));

        long long owned = numOwned_;
        MPI_Exscan(&owned, &dofStart_, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
        if (rank_ == 0) dofStart_ = 0;

        nsGlobalIdKernel<RealType><<<grid(), bs()>>>(n_, space_.isDof(), dofIndex_.data(), dofStart_, gid_.data());
        cudaCheckError();
        space_.prolong(gid_);
        long long missing = mars::countIf(thrust::counting_iterator<size_t>(0),
                                             thrust::counting_iterator<size_t>(n_),
                                             NsSyncedWithoutId<RealType>{space_.isSynced(), gid_.data()});
        MPI_Allreduce(MPI_IN_PLACE, &missing, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
        if (missing > 0)
        {
            if (rank_ == 0) std::cerr << "NavierStokes: " << missing << " node copies have no DOF\n";
            MPI_Abort(MPI_COMM_WORLD, 1);
        }
        rhs_.resize(numOwned_);
        x_.resize(numOwned_);

        long long fixedPressure = mars::countIf(thrust::counting_iterator<size_t>(0),
                                                   thrust::counting_iterator<size_t>(n_),
                                                   NsFlaggedDof<RealType>{space_.isDof(), pressureFixed_.data()});
        MPI_Allreduce(MPI_IN_PLACE, &fixedPressure, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
        if (fixedPressure == 0)
        {
            Vector& flag = work_[0];
            nsPinFirstDofKernel<RealType>
                <<<grid(), bs()>>>(n_, space_.isDof(), gid_.data(), pressureFixed_.data(), flag.data());
            cudaCheckError();
            space_.prolong(flag);
            nsFlagFromRealKernel<RealType><<<grid(), bs()>>>(n_, flag.data(), pressureFixed_.data());
            cudaCheckError();
        }
    }

    void buildOpenings(const std::vector<Opening<RealType>>& openings)
    {
        const RealType tolerance = RealType(1e-6) * box_.extent();
        for (const auto& opening : openings)
            if (hex_.count > 0)
                nsOpeningAreaKernel<KeyType, RealType, ElementTag><<<elemGrid(), bs()>>>(hex_, x(), y(), z(), opening, tolerance,
                                                                             openArea_[opening.axis].data());
        cudaCheckError();
        for (int d = 0; d < 3; ++d)
        {
            space_.restrict(openArea_[d]);
            space_.prolong(openArea_[d]);
        }
    }

    // The pattern of the local slot matrix, shared by the three matrices: every pair
    // of corners of a local element, and the diagonal of every slot (a node may touch
    // no local element: a ghost, or an owned node whose elements are all halos, and
    // its row still needs the diagonal). Sorted 64-bit (row, col) keys give the CSR
    // with sorted rows directly, at 8 bytes per pair once instead of a COO triplet
    // list per matrix.
    void buildPattern()
    {
        trace("pattern");
        const size_t pairs = N * N * hex_.count;
        thrust::device_vector<unsigned long long> keys(pairs + n_);
        if (hex_.count > 0)
            nsPatternKeysKernel<KeyType, N>
                <<<elemGrid(), bs()>>>(hex_, thrust::raw_pointer_cast(keys.data()));
        cudaCheckError();
        thrust::transform(thrust::device, thrust::counting_iterator<long long>(0),
                          thrust::counting_iterator<long long>((long long)n_), keys.begin() + pairs, NsDiagonalKey{});
        thrust::sort(thrust::device, keys.begin(), keys.end());
        size_t nnz = thrust::unique(thrust::device, keys.begin(), keys.end()) - keys.begin();
        csrCols_.resize(nnz);
        csrRowPtr_.resize(n_ + 1);
        thrust::transform(thrust::device, keys.begin(), keys.begin() + nnz, csrCols_.data(), NsPatternCol{});
        auto rowKeys = thrust::make_transform_iterator(thrust::counting_iterator<long long>(0), NsRowKey{});
        thrust::lower_bound(thrust::device, keys.begin(), keys.begin() + nnz, rowKeys, rowKeys + n_ + 1,
                            csrRowPtr_.data());
        slotGid_.resize(n_);
        slotDofRow_.resize(n_);
        nsSlotIdsKernel<RealType><<<grid(), bs()>>>(n_, space_.isDof(), dofIndex_.data(), gid_.data(),
                                                    thrust::raw_pointer_cast(slotGid_.data()), slotDofRow_.data());
        cudaCheckError();
    }

    // scale * K (+ c M with massCoefficient) over the local slots, without the removed
    // rows and columns, reduced to P^T A P over the DOFs: every copy's row is added into its
    // DOF's row by DofSpace, so no prolongation matrix and no sparse product are formed. The
    // removed DOFs get identity rows. With asymmetry, also returns max |a_ij - a_ji| / max |a_ij| over all ranks.
    HypreMatrix assembleReduced(RealType scale, const uint8_t* removed, const RealType* massCoefficient, bool withLift,
                                double* asymmetry)
    {
        thrust::device_vector<int> rows;
        thrust::device_vector<long long> cols;
        thrust::device_vector<HYPRE_Complex> values;
        {
            const size_t nnz = csrCols_.size();
            thrust::device_vector<HYPRE_Complex> slotValues(nnz, HYPRE_Complex(0));
            HYPRE_Complex* v = thrust::raw_pointer_cast(slotValues.data());
            // On a hanging mesh a hanging row or column reaches removed DOFs only through P, so the removed
            // rows and columns leave in restrictMatrix, the lift comes from hangingLift and the mass is the
            // lumped P^T V on the DOF diagonal.
            const uint8_t* removedHere = hanging_ ? nullptr : removed;
            if (hex_.count > 0)
                nsLaplacianCsrKernel<KeyType, RealType, ElementTag><<<elemGrid(), bs()>>>(
                    hex_, x(), y(), z(), cview(area_), scale, removedHere, cview(target_), view(lift_),
                    withLift && !hanging_ ? comps_ : 0, csrRowPtr_.data(), csrCols_.data(), v);
            if (numPieceElems_ > 0)
                nsPieceLaplacianCsrKernel<KeyType, RealType, ElementTag><<<pieceGrid(), bs()>>>(
                    hex_, pieces(), pieceWeight_.data(), scale, csrRowPtr_.data(), csrCols_.data(), v);
            if (!hanging_)
                nsDiagonalKernel<RealType><<<grid(), bs()>>>(n_, space_.isDof(), removed,
                                                             massCoefficient ? massLocal_.data() : nullptr,
                                                             massCoefficient ? *massCoefficient : RealType(0),
                                                             csrRowPtr_.data(), csrCols_.data(), v);
            else if (massCoefficient)
                nsDofMassDiagonalKernel<RealType><<<grid(), bs()>>>(n_, space_.isDof(), massDof_.data(),
                                                                    *massCoefficient, csrRowPtr_.data(),
                                                                    csrCols_.data(), v);
            cudaCheckError();
            if (asymmetry)
            {
                thrust::tuple<double, double> local = mars::transformReduce(
                    thrust::counting_iterator<size_t>(0), thrust::counting_iterator<size_t>(n_),
                    NsRowAsymmetry{csrRowPtr_.data(), csrCols_.data(), v}, thrust::make_tuple(0.0, 0.0), NsMaxPair{});
                double loc[2] = {thrust::get<0>(local), thrust::get<1>(local)}, glob[2];
                MPI_Allreduce(loc, glob, 2, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
                *asymmetry = glob[1] > 0 ? glob[0] / glob[1] : glob[0];
            }
            if (hanging_ && removed)
            {
                Vector removedFlag(n_);
                thrust::transform(thrust::device, removed, removed + n_, removedFlag.data(), NsFlagToReal<RealType>{});
                space_.restrictMatrix(csrRowPtr_.data(), csrCols_.data(), static_cast<const HYPRE_Complex*>(v),
                                      thrust::raw_pointer_cast(slotGid_.data()), slotDofRow_.data(), rows, cols,
                                      values, static_cast<const HYPRE_Complex*>(removedFlag.data()));
            }
            else
                space_.restrictMatrix(csrRowPtr_.data(), csrCols_.data(), static_cast<const HYPRE_Complex*>(v),
                                      thrust::raw_pointer_cast(slotGid_.data()), slotDofRow_.data(), rows, cols,
                                      values);
        }
        trace("assembled");
        HypreMatrix reduced = hypreFromEntries(MPI_COMM_WORLD, dofStart_, numOwned_, globalDofs(), rows, cols, values);
        trace("P^T A P");
        return reduced;
    }

    // a1 = M / dt + nu K and a2 = 3 M / (2 dt) + nu K, K the CVFEM Laplacian,
    // with the fixed velocity DOFs removed. The lift of the removed
    // columns is gathered while assembling a1 (it is the same for a2).
    void buildViscousSolvers()
    {
        const RealType c1  = RealType(1) / prm_.dt;
        const RealType c2  = RealType(3) / (RealType(2) * prm_.dt);
        // Three levels: on the channel at 256 and 1024 GPUs they gave the same velocity iterations and 3 to 5% less
        // time per step; the coarser levels cost mostly communication. MARS_VAMG_MAX_LEVELS overrides.
        constexpr int velocityLevels = 3;
        viscousBdf1_ = std::make_unique<HypreAmgPcgSolver>("MARS_VAMG", velocityLevels, gmres_);
        viscousBdf1_->setup(MPI_COMM_WORLD, assembleReduced(prm_.nu, fixed_.data(), &c1, true, nullptr), prm_.tolerance,
                            prm_.maxIter);
        trace("velocity AMG (BDF1)");
        if (hanging_) hangingLift();
        else
            for (int d = 0; d < comps_; ++d)
                space_.restrict(lift_[d]);
        if (!prm_.bdf2) return;
        viscousBdf2_ = std::make_unique<HypreAmgPcgSolver>("MARS_VAMG", velocityLevels, gmres_);
        viscousBdf2_->setup(MPI_COMM_WORLD, assembleReduced(prm_.nu, fixed_.data(), &c2, false, nullptr),
                            prm_.tolerance, prm_.maxIter);
        trace("velocity AMG (BDF2)");
    }

    // lift = -nu P^T K P t, t the prescribed velocity at the fixed DOFs and 0 elsewhere: what the removed
    // columns move to the right-hand side.
    void hangingLift()
    {
        Vector& t = work_[0];
        for (int d = 0; d < comps_; ++d)
        {
            nsFixedTargetKernel<RealType>
                <<<grid(), bs()>>>(n_, space_.isDof(), fixed_.data(), target_[d].data(), t.data());
            cudaCheckError();
            space_.prolong(t);
            applyLaplacian(t, lift_[d]);
            thrust::transform(thrust::device, lift_[d].data(), lift_[d].data() + n_, lift_[d].data(),
                              NsScaleBy<RealType>{-prm_.nu});
        }
    }

    // K over the DOFs with identity rows where p = 0; the operator of the flux correction.
    void buildPressureSolver()
    {
        double asymmetry = 0;
        pressure_        = std::make_unique<HypreAmgPcgSolver>("MARS_PAMG", 25, gmres_);
        pressure_->setup(MPI_COMM_WORLD,
                         assembleReduced(RealType(1), pressureFixed_.data(), nullptr, false, &asymmetry),
                         prm_.tolerance, prm_.maxIter);
        trace("pressure AMG");
        checkPressureOperator();
        if (hanging_ && !gmres_) checkPressureSymmetry();
        // The velocity matrices add only a diagonal mass to nu K, so this covers them too.
        if (rank_ == 0 && hanging_)
            std::cout << "Hanging nodes: " << splitFaces() << " split faces on rank 0, " << (gmres_ ? "GMRES" : "PCG")
                      << " for both systems\n";
        else if (rank_ == 0)
        {
            std::cout << "Pressure matrix symmetry: max |a_ij - a_ji| / max |a_ij| = " << std::scientific
                      << asymmetry << std::defaultfloat << "\n";
            if (!(asymmetry <= 1e-10))
                std::cerr << "NavierStokes: warning: the matrices are not symmetric (distorted hexahedra?). Both "
                             "systems use PCG, which assumes symmetry and is validated on box-shaped hexahedra only.\n";
        }
    }

    // K x from Hypre against the matrix-free K x of the time step, for a varied
    // x that is zero where p = 0. Stops if they differ.
    void checkPressureOperator()
    {
        Vector& xs      = work_[1];
        Vector& matFree = work_[2];
        nsTestVectorKernel<RealType><<<grid(), bs()>>>(n_, space_.isDof(), pressureFixed_.data(), gid_.data(), 7919,
                                                       xs.data());
        cudaCheckError();
        space_.prolong(xs);
        applyLaplacian(xs, matFree);

        Vector xDof(numOwned_), assembled(numOwned_);
        nsToDofKernel<RealType><<<grid(), bs()>>>(n_, space_.isDof(), dofIndex_.data(), xs.data(), xDof.data());
        cudaCheckError();
        pressure_->apply(xDof.data(), assembled.data());
        NsOperatorDifference<RealType> diff{space_.isDof(), pressureFixed_.data(), dofIndex_.data(), matFree.data(),
                                            assembled.data()};
        thrust::tuple<double, double> local = mars::transformReduce(
            thrust::counting_iterator<size_t>(0), thrust::counting_iterator<size_t>(n_), diff,
            thrust::make_tuple(0.0, 0.0), NsMaxPair{});
        double loc[2] = {thrust::get<0>(local), thrust::get<1>(local)}, glob[2];
        MPI_Allreduce(loc, glob, 2, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
        double relative = glob[1] > 0 ? glob[0] / glob[1] : glob[0];
        if (rank_ == 0)
            std::cout << "Pressure operator: assembled vs matrix-free, max |difference| / max |Kx| = "
                      << std::scientific << relative << std::defaultfloat << "\n";
        if (!(relative <= 1e-10))
        {
            if (rank_ == 0) std::cerr << "NavierStokes: the assembled pressure operator is wrong\n";
            MPI_Abort(MPI_COMM_WORLD, 1);
        }
    }

    // y . A x against x . A y for two varied x, y that are zero where p = 0: PCG needs the assembled P^T K P to be
    // symmetric. Stops if it is not.
    void checkPressureSymmetry()
    {
        Vector dof[2], action[2];
        for (int k = 0; k < 2; ++k)
        {
            Vector& slots = work_[1];
            nsTestVectorKernel<RealType><<<grid(), bs()>>>(n_, space_.isDof(), pressureFixed_.data(), gid_.data(),
                                                           k == 0 ? 7919 : 104729, slots.data());
            dof[k].resize(std::max(numOwned_, 1));
            action[k].resize(std::max(numOwned_, 1));
            nsToDofKernel<RealType><<<grid(), bs()>>>(n_, space_.isDof(), dofIndex_.data(), slots.data(),
                                                      dof[k].data());
            cudaCheckError();
            pressure_->apply(dof[k].data(), action[k].data());
        }
        auto dot = [&](const Vector& a, const Vector& b) {
            double local = numOwned_ ? mars::transformReduce(thrust::counting_iterator<size_t>(0),
                                                             thrust::counting_iterator<size_t>(numOwned_),
                                                             NsDotTerm<RealType>{a.data(), b.data()}, 0.0,
                                                             thrust::plus<double>())
                                     : 0.0;
            double global = 0;
            MPI_Allreduce(&local, &global, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
            return global;
        };
        const double yAx = dot(dof[1], action[0]), xAy = dot(dof[0], action[1]);
        const double relative = std::abs(yAx - xAy) / std::max(std::max(std::abs(yAx), std::abs(xAy)), 1e-300);
        if (rank_ == 0)
            std::cout << "Pressure matrix symmetry: |y.Ax - x.Ay| / |y.Ax| = " << std::scientific << relative
                      << std::defaultfloat << "\n";
        if (!(relative <= 1e-10))
        {
            if (rank_ == 0) std::cerr << "NavierStokes: the hanging-node matrix is not symmetric, PCG does not apply\n";
            MPI_Abort(MPI_COMM_WORLD, 1);
        }
    }

    template<class Term>
    double dofSum(Term term) const
    {
        double local = mars::transformReduce(thrust::counting_iterator<size_t>(0),
                                                thrust::counting_iterator<size_t>(n_), term, 0.0,
                                                thrust::plus<double>());
        double global = 0;
        MPI_Allreduce(&local, &global, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
        return global;
    }

    void allocate(Vector& a)
    {
        a.resize(n_);
        zero(a);
    }
    void zero(Vector& a) { cudaMemsetAsync(a.data(), 0, a.size() * sizeof(RealType)); }
    void copy(const Vector& from, Vector& to)
    {
        cudaMemcpyAsync(to.data(), from.data(), n_ * sizeof(RealType), cudaMemcpyDeviceToDevice);
    }
    // At least one block: a rank may own no elements, and an empty grid is a launch error.
    int bs() const { return prm_.blockSize; }
    int grid() const { return std::max(1, int((n_ + bs() - 1) / bs())); }
    int elemGrid() const { return std::max(1, int((hex_.count + bs() - 1) / bs())); }
    int pieceGrid() const { return std::max(1, int((numPieceElems_ + bs() - 1) / bs())); }
    NsPieces pieces() const { return {pieceElem_.data(), pieceMask_.data(), pieceStart_.data(), numPieceElems_}; }

    Domain& domain_;
    Params prm_;
    size_t n_;
    int rank_;
    const bool pressureGuess_ = std::getenv("MARS_PRESSURE_GUESS") != nullptr;
    int comps_;
    const bool hanging_;
    // GMRES where the hanging matrices are not symmetric: the hex pieces. On tets the Laplacian is the P1 stiffness
    // and the pieces cancel after P^T, so P^T K P stays symmetric and PCG applies (checkPressureSymmetry). On the
    // 720k-tet mesh GMRES made a conforming step 73% slower than PCG (job 5653486).
    const bool gmres_;
    Space space_;
    Elements<KeyType, N> hex_{};
    Box<RealType> box_{};

    int steps_            = 0;
    bool lastBdf2_        = false;
    int velocityIters_[3] = {0, 0, 0};
    int pressureIters_    = 0;
    Timing timing_;

    // Conditions per node slot
    cstone::DeviceVector<uint8_t> fixed_;         // velocity prescribed
    cstone::DeviceVector<uint8_t> pressureFixed_; // p = 0
    Vector target_[3];                            // prescribed velocity
    Vector openArea_[3];                          // outward area vector of the opening faces

    // DOFs
    int numOwned_         = 0;
    long long dofStart_   = 0;
    cstone::DeviceVector<int> dofIndex_; // local DOF index of each DOF slot
    Vector gid_;                         // global DOF id of each slot's DOF
    cstone::DeviceVector<int> csrRowPtr_, csrCols_; // pattern of the local slot matrices
    // cstone::DeviceVector has no signed 64-bit instantiation, so this one is a thrust vector.
    thrust::device_vector<long long> slotGid_; // global DOF id of each slot's DOF
    cstone::DeviceVector<int> slotDofRow_;         // local row of each DOF slot, -1 elsewhere

    // Geometry and solvers
    Vector area_[3]; // sub-control face area vectors, numFaces per local element
    Vector flux_;    // stabilized face fluxes F, numFaces per local element
    Vector massLocal_, massDof_;
    Vector lift_[3];
    Vector source_[3]; // P^T (V f) of the body force
    bool hasForce_ = false;

    // Split faces (hanging meshes): the listed local elements and their pieces
    size_t numPieceElems_ = 0;
    long long numPieces_  = 0;
    cstone::DeviceVector<int> pieceElem_, pieceStart_;
    cstone::DeviceVector<uint8_t> pieceMask_;
    Vector pieceArea_[3], pieceWeight_, pieceFlux_, pieceWork_;
    std::unique_ptr<HypreAmgPcgSolver> viscousBdf1_, viscousBdf2_, pressure_;

    // Work vectors
    Vector um1_[3];   // u^{n-1}
    Vector star_[3];  // u*
    Vector sstar_[3]; // u**
    Vector adv_[3];   // N(u^n)
    Vector advm1_[3]; // N(u^{n-1})
    Vector g_[3];     // M^-1 D^T q
    Vector div_, divStar_, phi_;
    Vector work_[3], faceWork_;
    Vector rhs_, x_; // DOF order
};

} // namespace fem
} // namespace mars
