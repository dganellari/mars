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
the hexes of the middle half are split into 8. Coarse vertices are moved by a smooth map
(`--distort`), and every other node sits where its coarse cell's trilinear map puts it,
as red refinement does. The element fluxes are MARS's: 12 sub-control surfaces per hex, with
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
| free | 1.45e-1 | 6.18e-1 / 2.59e-1 / 1.67e-1 | 1.25, 1.09 |
| free+if | 3.6e-15 | 1.30e-1 / 3.72e-2 / 1.75e-2 | 1.81, 1.86 |
| tied | 6.5e-5 | 7.67e-2 / 2.18e-2 / 1.07e-2 | 1.82, 1.76 |
| tied+if | 3.4e-15 | 8.22e-2 / 2.25e-2 / 1.04e-2 | 1.87, 1.89 |

- The current treatment fails the patch test and converges at first order.
- On an axis-aligned mesh `tied` also passes the patch test exactly: in each quarter the
  missing fluxes cancel when `P^T` folds the hanging rows into the corners. Distortion breaks
  that cancellation (6.5e-5).
- With interface fluxes both variants pass the patch test to rounding on the distorted mesh.
  `tied+if` is insensitive to the side the interface gradient comes from (coarse, fine or
  average give 1.04e-2, 1.01e-2, 1.03e-2 at n = 12). `free+if` depends on it (1.75e-2,
  2.34e-2, 1.15e-2).
- Every variant conserves globally: the residuals of any field sum to zero.
- The same ordering holds with SCS-centre points (`--centres`).

## Choice for the scalar equation: tied + interface flux

- It reuses `HangingNodes` and `DofSpace` as they are, including their multi-rank paths.
- The interface flux needs only the coarse element: its 8 nodes and the trilinear gradient at
  each piece's centre. No fine-element lookup.
- The flux of a piece is added to row `a` and subtracted from the rows of the hanging node's
  parents with its weights, so the kernel writes straight into the restricted system. The
  restricted sparsity is that of `tied`: the parents are corners of the coarse face.
- CVFEM matrices are not symmetric on distorted hexes, so the solve uses BiCGStab or GMRES.

The nonconforming faces come from the split-face records the refiner already emits: a hanging
face centre names the four corner keys of its coarse face.

## Plan

1. **Scalar CVFEM on Hex8 (GPU).** Assemble the CVFEM element matrices on slots, add the
   interface-flux kernel, restrict with `DofSpace`, solve with BiCGStab + BoomerAMG.
   Gates against this reference on the same meshes (cube with a refined box, distorted):
   patch test to rounding, error and rate, residual sum zero; identical results on 1, 4 and
   8 ranks.
2. **Navier–Stokes.** The pressure equation is the scalar operator. Momentum and the mass
   fluxes (Rhie–Chow) need the same pieces. Open question: `tied` merges each hanging node's
   control volume into its parents, so mass is conserved on these merged volumes, not on each
   fine control volume. Check in this reference (steady Stokes and an advection test) before
   choosing between `tied+if` and `free+if` for the flow.
3. **Tet4.** Red-refined tetrahedra have hanging edge midpoints only; the pieces lie on
   triangular faces. Same reference first.
