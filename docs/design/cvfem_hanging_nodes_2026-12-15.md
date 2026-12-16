# Hanging nodes in CVFEM and Navier–Stokes (2026-12-15)

## The gap

Red refinement leaves nodes in the middle of edges and faces of the coarser neighbours.
Galerkin P1/Q1 already handles them: `HangingNodes` finds each hanging node and its parents,
and `DofSpace` solves `P^T A P` (`mars_amr_galerkin`). The CVFEM and Navier–Stokes AMR
drivers do not: they keep hanging nodes as free unknowns, and nothing carries flux across the
coarse/fine faces (`docs/AMR-Module.md`).

In vertex-centred CVFEM, element faces lie inside control volumes, so a conforming mesh needs
no flux on them. On a face where one coarse hex meets four fine hexes this is no longer true.
The coarse side of each quarter of the face belongs to the control volume of one coarse
corner `a`. The fine side is split among four fine nodes: `a`, two edge midpoints and the
face centre. Three of the sixteen pieces of each quarter therefore separate the control
volume of `a` from that of a different node, and no element flux crosses them: 12 missing
pieces per coarse/fine face.

## Reference experiment

`docs/design/cvfem_hanging_ref.py` (NumPy only). The mesh is the unit cube with `n^3` hexes;
the hexes whose centroid lies in the middle half are split into 8. Coarse vertices are moved
by a smooth map that keeps the cube's faces planar (`--distort`), and every other node sits
where its coarse cell's trilinear map puts it, as red refinement does. The element fluxes are MARS's: 12 sub-control surfaces per hex, with
exact area vectors and the trilinear gradient at the shifted points (edge midpoints). The
problem is `-lap u = f` with Dirichlet data. Four treatments:

| Variant | Hanging nodes | Interface flux |
|---|---|---|
| free | unknowns with their own control-volume equation | none (what MARS does today) |
| free+if | unknowns | added on the 12 pieces |
| tied | `u = P u_r`, rows summed with `P^T` (the Galerkin machinery) | none |
| tied+if | `u = P u_r`, `P^T` | added |

Distorted mesh, shifted points, interface gradient from the coarse element:

| Variant | Patch residual (linear u) | Max nodal error n = 4 / 8 / 12 | Rates |
|---|---|---|---|
| free | 1.35e-1 | 5.92e-1 / 2.65e-1 / 1.69e-1 | 1.16, 1.11 |
| free+if | 3.6e-15 | 1.67e-1 / 4.90e-2 / 2.31e-2 | 1.77, 1.85 |
| tied | 7.9e-4 | 9.13e-2 / 3.21e-2 / 1.48e-2 | 1.51, 1.91 |
| tied+if | 3.7e-15 | 8.93e-2 / 3.08e-2 / 1.41e-2 | 1.53, 1.92 |

- The current treatment fails the patch test and converges at first order.
- On an axis-aligned mesh `tied` also passes the patch test exactly: in each quarter the
  missing fluxes cancel when `P^T` folds the hanging rows into the corners. Distortion breaks
  that cancellation (7.9e-4).
- With interface fluxes both variants pass the patch test to rounding on the distorted mesh.
  `tied+if` is insensitive to the side the interface gradient comes from (coarse, fine or
  average give 1.41e-2, 1.44e-2, 1.43e-2 at n = 12). `free+if` depends on it (2.31e-2,
  2.46e-2, 1.18e-2).
- Every variant conserves globally: the residuals of any field sum to zero.
- The same ordering holds with SCS-centre points (`--centres`).

## Choice for the scalar equation: tied + interface flux

- It reuses `HangingNodes` and `DofSpace` as they are, including their multi-rank paths.
- The interface flux needs only the coarse element: its 8 nodes and the trilinear gradient at
  each piece's centre. No fine-element lookup.
- The flux of a piece is added to row `a` and subtracted from the rows of the hanging node's
  parents with its weights, so the kernel writes straight into the restricted system. The
  restricted sparsity is that of `tied`: the parents are corners of the coarse face.
- CVFEM matrices are not symmetric on distorted hexes (nor with the pieces), so the solve
  uses GMRES with BoomerAMG.

The nonconforming faces come from the split-face records the refiner already emits: a hanging
face centre names the four corner keys of its coarse face.

## Scalar CVFEM on the GPU

`fem/mars_cvfem_hanging_element.hpp` (element matrix with the pieces), `fem/mars_cvfem_hanging.hpp`
(split faces of the own elements from the refiner's records), driver `mars_amr_cvfem_hanging`,
meshes `tests/amr/data/cvfem_hanging` (written by the reference). Daint job 5640478, H100, against
`.review/cvfem-hanging-20261215/check.py`:

| Mesh | Elements | DOFs | Hanging | Split faces | tied linear | tied+if linear | tied sine | tied+if sine |
|---|---|---|---|---|---|---|---|---|
| cube4 | 120 | 151 | 72 | 24 | 6.421064e-4 | 4.5e-12 | 9.131257e-2 | 8.928133e-2 |
| cube8 | 897 | 966 | 328 | 110 | 4.120897e-4 | 6.7e-12 | 3.785329e-2 | 3.686112e-2 |

All values equal the reference; the linear `tied+if` errors are the GMRES tolerance. cube8 gives
the same sine error on 1, 4 and 8 ranks, two refinement levels keep the patch test exact on 1 and
4 ranks, the 12 SCS fluxes equal the production kernel's to 3.7e-16, and `mars_amr_galerkin`
still passes.

## Navier–Stokes

The pressure equation is the scalar operator; the momentum equation and the mass fluxes need
the same pieces. `docs/design/cvfem_hanging_ns_ref.py` runs the scheme of `fem/mars_navier_stokes.hpp`
(Chorin projection, pressure solve with K, Rhie–Chow face flux
`F = A.(u_L + u_R)/2 - h [(grad p . A) + A.(g_L + g_R)/2]`, `g = M^-1 D^T p`, skew-symmetric
advection, BDF1) on the same meshes, with each piece treated as one more face from the coarse
corner to the hanging node. Test: steady forced flow on the unit cube, `u = curl(psi, 0, psi)/4`
with `psi = sin^2(pi x) sin^2(pi y) sin^2(pi z)` (divergence free, zero on the whole boundary)
and `p = cos(pi x) cos(pi y) cos(pi z)/2`, `nu = 0.1`, `dt = 0.01`, stepped until the change
is below 1e-10. At the steady state `phi = 0`, so the error is the spatial one.

Without the Rhie–Chow terms (plain edge averages) the pressure checkerboard is free: the
steady state does not exist on distorted meshes and the pressure drifts, on uniform meshes too.
That is a property of the plain scheme, not of the hanging nodes.

Max nodal error over all nodes, velocity / pressure, distorted meshes, with the first wall treatment
(`g` kept at the fixed nodes, see "Wall nodes" below):

| Variant | n = 4 | n = 8 | n = 12 | Imbalance of a hanging node's own CV (n = 12) |
|---|---|---|---|---|
| free | 0.553 / 3.35 | 0.675 / 3.14 | 0.438 / 3.53 | 4e-19 |
| free+if | 0.534 / 3.30 | 0.215 / 1.56 | 0.291 / 2.68 (2866 steps) | 8e-19 |
| tied | 0.581 / 3.96 | 0.235 / 1.56 | 0.112 / 0.739 | 1.7e-3 |
| tied+if | 0.585 / 3.76 | 0.232 / 1.56 | 0.112 / 0.741 | 1.1e-4 |
| uniform mesh, same n | 0.505 / 4.15 | 0.226 / 1.48 | 0.114 / 0.733 | – |

- Tied hanging nodes give the errors of the uniform mesh with the same coarse spacing. Free
  hanging nodes (today's AMR drivers) do not converge.
- The mass balance `P^T D_F F` is zero to rounding (1e-17) in every variant: on the merged
  control volumes of the tied unknowns, on every control volume of the free ones. This answers
  the open question: merged volumes are enough, because every field lives on the same tied
  unknowns. A uniform scalar advected by `F` stays uniform exactly when `P^T D_F F = 0`.
- The pieces barely change the tied errors here, but they cut the imbalance of each hanging
  node's own control volume 15x and make the viscous and pressure operators pass the patch test.
- The pressure errors are large on these coarse meshes for the uniform mesh as well: the
  nodal-gradient term at wall nodes (`D^T p` has no boundary faces) is the production scheme's.

Wall nodes. The predictor adds `h g` only where the velocity is free (`Q`), but the Rhie–Chow flux
of the projection took `g` back at every node, wall nodes included, where `u**` is prescribed and
carries no pressure gradient. Taking it with `Q` there too, as the predictor does, is consistent, and
it is what tets need: without it the tet scheme diverges, even on a uniform mesh and without
advection. On hexes it lowers the velocity errors 1.5 to 1.8 times and the pressure errors 2.0 to 2.3
times (DOF nodes, velocity / pressure):

| Hex mesh | tied, `g` at walls | tied, `Q g` | tied+if, `Q g` | uniform, `Q g` |
|---|---|---|---|---|
| n = 4 | 5.056e-1 / 3.956 | 3.346e-1 / 2.005 | 3.413e-1 / 2.080 | 3.271e-1 / 2.111 |
| n = 8 | 2.259e-1 / 1.556 | 1.265e-1 / 0.669 | 1.251e-1 / 0.702 | 1.341e-1 / 0.715 |

`NavierStokes` uses `Q g` since this change (user decision, 2026-12-15), so the conforming cavity
and channel results change too; the periodic TGV has no fixed nodes and does not.

Cavity check, Daint job 5653486 (`.review/cvfem-hanging-perf-20261216`): the Re = 100 cavity to t = 25
(steady: KE changes 2e-7 per 1000 steps), with `Q g` and with the one line reverted, on 16^3, 32^3, 64^3.
Both converge at second order to the same steady flow: Richardson limits of the kinetic energy
2.6823e-2 and 2.6870e-2 (0.17% apart), centreline extremes on 64^3 within 0.03%. The 9% difference on
16^3 is discretization error; with `Q g` the kinetic-energy error is 1.3 to 1.5 times smaller on every
grid (18.7 / 4.9 / 1.2% against 28.2 / 6.5 / 1.5%).

Implementation: `NavierStokes` takes the `HangingNodes` (last constructor argument). Its
`DofSpace` ties the hanging nodes; separate kernels, launched only on hanging meshes, add the
pieces to every face operator (stabilized flux, flux correction, `D_F`, advection, `D^T`, the
assembled K); the conforming path is untouched. On a hanging mesh the removed rows and columns
leave in `DofSpace::restrictMatrix`, the lift of prescribed velocities is the matrix-free
`-nu P^T K P t`, the mass on the viscous diagonal is the lumped `P^T V`, and both systems use
GMRES. `setBodyForce` adds `P^T (V f)` to the predictor. Driver `mars_amr_ns_hanging` runs the
test above; `cvfem_hanging_ns_ref.py` gives its expected values (errors at the DOF nodes,
`Q g`):

| Mesh | tied u / p | tied+if u / p | uniform u / p |
|---|---|---|---|
| cube4 | 3.346484724e-1 / 2.004639088 | 3.413095375e-1 / 2.079768912 | 3.271268469e-1 / 2.111154690 |
| cube8 | 1.265056718e-1 / 0.6692758783 | 1.251030812e-1 / 0.7022803099 | 1.340736102e-1 / 0.7147025449 |

Daint job 5641672 (H100, `.review/cvfem-hanging-ns-20261215/check.py`), with `g` at the walls: the
values of the reference with that treatment (5.108149338e-1 / 3.755536654 for cube4 tied+if, and so
on) and the uniform-mesh controls agree to all printed digits (10), as do the steps to the
steady state; cube8 gives the same on 1, 4 and 8 ranks, two refinement levels the same on 1 and 4
ranks; continuity at most 8e-15 per unit volume; the assembled pressure operator equals the
matrix-free one to 2e-15. The conforming lid-driven cavity gives the same kinetic energy as before
this change (commit 1283f35cc) and on 4 ranks as on 1.

## Tet4

`docs/design/cvfem_hanging_tet_ref.py`: the unit cube in 6 Kuhn tets per cell, the coarse tets whose
centroid lies in the middle half split with MARS's red refinement (`core/mars_tet_red.hpp`,
octahedron cut along 02-13), the same distortion. Hanging nodes are edge midpoints only. The
element is MARS's median dual (`fem/mars_cvfem_tet_area.hpp`); on a linear tet its flux form equals
the P1 stiffness (3e-16).

On a coarse face against four fine triangles, corner `x` meets the midpoint `m` of edge `xy` in two
pieces: `m`'s part of the corner triangle (`|face|/12`) and half of its part of the middle triangle
(`|face|/24`). From `y` to `m` the pieces have the same total area, `|face|/8`, and the coarse tet's
gradient is constant. Folding `m`'s row into `x` and `y` with weight 1/2 therefore cancels the pieces
exactly: `|P^T (K_if - K) P| / |P^T K P| = 4e-16`, and `tied` = `tied+if` for any field. Tets need
the constraint only, no split faces. With the fine tets' gradients the pieces no longer cancel but
change the error by less than 0.5%.

| Variant | Patch residual | Max nodal error n = 4 / 8 (distorted, all nodes) |
|---|---|---|
| free | 1.5e-1 | 8.62e-1 / 3.57e-1 |
| free+if | 4.0e-15 | 4.53e-1 / 1.27e-1 |
| tied = tied+if | 2.7e-15 | 1.38e-1 / 6.57e-2 |

The tied errors converge at second order (n = 8 to 12: 2.09 distorted, 1.73 undistorted). The
largest errors are at hanging nodes, whose values are interpolated along a coarse edge; over the
regular nodes the distorted mesh gives 7.87e-2 / 2.80e-2, about twice the uniform mesh's.

GPU: `mars_amr_cvfem_hanging --element=tet` (median-dual element, tied hanging nodes, no pieces).
`--check-scs` compares its area vectors with `precomputeTetAreaVectors` and K with the P1 stiffness.
On `tests/amr/data/cvfem_hanging/tet_cube{4,8}_d15.mesh` the driver reports the max error over all
nodes, hanging ones included. On these meshes it is at a hanging node.

| Mesh | Elements | DOFs | Hanging | linear | sine, all nodes | sine, regular nodes |
|---|---|---|---|---|---|---|
| tet_cube4 | 650 | 141 | 69 | < 1e-10 | 1.377300e-1 | 7.873767e-2 |
| tet_cube8 | 5305 | 939 | 361 | < 1e-10 | 6.566660e-2 | 2.796376e-2 |

GPU result, job 5649142: the sine errors equal the all-node column to 7 digits, on 1, 4 and 8 ranks
for tet_cube8. Linear is exact to 8.1e-12, also after a second refinement (2883 tets, 264 hanging,
1 and 4 ranks). The Galerkin tet run and the hex cases of the templated driver pass unchanged.

### Navier–Stokes on tets

`NavierStokes<KeyType, RealType, TetTag>`: the kernels take the element as a parameter (`NsElement`:
corners, SCS faces from L to R, the weights `grad N . A`, the pieces), the hex path is the same code.
The tet element is the scalar one above, with its constant gradient as the compact face gradient and a
quarter of the volume per node. Unlike the diffusion pieces, the flux pieces do not cancel: their face
values at `x` and `y` differ. A split tet face therefore carries six pieces, one from each corner `x`
to each midpoint `m` of its two edges in the face, of area `A_face/8` (the two polygons of each pair
lie in the flat face and add up to it, checked to 6e-16), with the coarse gradient; `m`'s end lands
on `x` and `y` with weight 1/2. The refiner records only split edges for tets, so a face of an own tet
is split when its three edges are split and one of its four finer triangles is a face of a local
element (`splitFaceMask`). Tets are limited to non-periodic 3D meshes for now.

Reference, `cvfem_hanging_ns_ref.py --element tet` (errors at the DOF nodes, `Q g`; split faces 46 and
244; continuity at most 1.3e-14):

| Mesh | tied u / p | tied+if u / p | uniform u / p |
|---|---|---|---|
| tet_cube4 | 2.991104153e-1 / 1.784172099 | 2.740718454e-1 / 1.950522539 | 3.075080504e-1 / 1.771415906 |
| tet_cube8 | 6.906794764e-2 / 0.3941505480 | 6.191012081e-2 / 0.4034297673 | 6.741627499e-2 / 0.3874871219 |

The errors fall 4.3 to 4.8 times from n = 4 to 8, refined meshes as accurate as uniform ones. The pieces
cut the mass imbalance of the hanging nodes' own control volumes 11x (4.2e-3 to 3.9e-4 at n = 8).

GPU result, Daint job 5649851 (H100, `.review/cvfem-hanging-tetns-20261215/check.py`): all twelve hex and
tet values of the two tables above agree with the reference to 1e-6 relative (most to 9 digits), with
the reference's mesh counts and split faces (24/110 hex, 46/244 tet); tet_cube8 and cube8 give the same
on 1, 4 and 8 ranks, two refinement levels the same on 1 and 4 ranks (tets: 2883 elements, 166 split
faces); continuity at most 1.1e-14; the assembled pressure operator equals the matrix-free one. The
periodic TGV gives the previous commit's kinetic energy to all 11 printed digits on 1 and 4 ranks
(KE/KE_Stokes 1.0015017), so the element refactor leaves the hex kernels unchanged. With `Q g` the
16^3 cavity's kinetic energy at t = 0.5 and 1 is 9.3% and 8.3% lower than before and the channel's
`|u|_M` 1e-4 lower, the same on 4 ranks as on 1; the cavity has no reference in this job, so which
value is closer to the true flow is not established here.

## Cost

Daint job 5653486, H100, 30 BDF1 steps of the forced flow (the last 25 timed), relative solver tolerance
1e-10. Hex mesh 80^3 (531k DOFs) and refined (889k DOFs, 33.5k hanging, 11.2k split faces); tet mesh 40^3
(69k DOFs) and refined (111k DOFs, 9.3k hanging, 6.2k split faces). One GPU, ms per step:

| | conforming, PCG | conforming, GMRES | hanging, no pieces | hanging, pieces |
|---|---|---|---|---|
| hex | 75.9 | 96.8 | 152.6 | 156.5 |
| tet | 24.0 | 41.5 | 48.6 | 49.0 |

Per DOF, the hanging mesh costs what the conforming one does with the same solver (hex 172 against
182 ns per DOF); the pieces add 1 to 3%. The cost is GMRES: 28% (hex) and 73% (tet) on the same mesh.
On 8 GPUs these meshes are too small to scale (9k to 111k DOFs per GPU) and show the same GMRES penalty.
The tet matrices stay symmetric with hanging nodes (P1 stiffness, pieces that cancel after `P^T`), so
`NavierStokes` uses PCG on hanging tet meshes and checks `y.Ax = x.Ay` at setup; hex pieces make the
matrices non-symmetric and keep GMRES.

Daint job 5653607 (`.review/cvfem-hanging-pcg-20261216`): with PCG the tet values equal the GMRES ones of job
5649851 to all printed digits, on 1, 4 and 8 ranks and two levels; the symmetry check gives at most 1.2e-15 in
all 16 runs. The refined tet step takes 29.4 instead of 49.0 ms on one GPU (138 instead of 195 ms on 8 GPUs),
and the conforming-mesh hanging path 23.9 instead of 41.5 ms, the same as the conforming path (24.1 ms).

## Plan

1. **Scalar CVFEM on Hex8 (GPU).** Done (job 5640478).
2. **Navier–Stokes (Hex8).** Done (job 5641672).
3. **Scalar CVFEM on Tet4 (GPU).** Done (job 5649142); constraint only, no pieces.
4. **Navier–Stokes on Tet4, and `Q g` at the walls for both elements.** Done (job 5649851).
5. **Cost and the cavity check.** Done (job 5653486). PCG on hanging tets: done (job 5653607).
