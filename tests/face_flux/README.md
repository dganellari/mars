# Face-flux projection checks

`useFaceFlux` keeps a flux per (element, sub-control surface). The corrector updates it with exactly
K's face form, and the pressure outlets keep their continuity equation: Robin rows closed by the
boundary face, `u · A_b`.

**Supported**, checked collectively by `validateFaceFlux` before a step changes anything:
- Hypre's assembled pressure operator, either DDT assembled into `Apre`, or K with the divT gradient
  (`useLegacyGradient = false`). The outlet rows assume the corrector's difference-form gradient; the
  legacy gradient carries its own boundary closure and would double the outlet correction. The outlet
  rows are row-only, so the solve uses GMRES; the `MARS_HYPRE_KRYLOV` override does not apply.
- **A pressure gauge:** eligible outlets (owned pressure-outlet nodes with free velocity and an
  outward area), whose rows fix the level, and no pin; or no eligible outlet and a pin, which is then
  a real row of the operator.

**Rejected:** matrix-free DDT CG, `MARS_HYPRE_USE_DDT`, the Rhie-Chow/VMS options, the FEM
projection, periodic boundaries, an outlet beta, and `faceFluxConvection` without `implicitAdvection`
(that convection is assembled into the velocity matrix, so the step would otherwise skip it and run the
explicit nodal advection). Each raises `std::invalid_argument` on every rank.

**A nonzero initial velocity:** setup leaves the stored flux at 0, a fluid at rest. A caller that sets
an initial velocity calls `initFaceFluxFromVelocity` after it, on every rank; otherwise the first
step's convection sees no flow.

**Flow entering through a pressure opening:** `faceFluxBackflowBeta` is the share of the entering
momentum that the convection drops. 1, the default, damps backflow at an outlet; 0 keeps it all, for an
opening the flow is meant to enter. `d_faceFluxBackflowBetaNode` sets it per node instead: every local
node, ghosts included, on every rank, or empty on all of them; anything else raises
`std::invalid_argument` on every rank.

**Each opening flux enters once.** The eligible outlets' `u · A_b` comes from the face flux. The
inlet and ineligible outlet nodes take theirs from the SCS term (`useOpeningFluxSource = false`) or
from the prescribed source (`true`), on DDT and on K alike: the SCS term is active for face flux on
K too, since K's RHS is built from the same nodal divergence. The final control-volume balance adds
the same terms as the pressure RHS.

**The self-check** runs once, before the first face-flux solve, and aborts on a mismatch. It compares
K's face form with the assembled operator on every row but the pin. On the outlet rows it includes
`-β g · A_b`, with `g` the corrector's own gradient.

```sh
cmake -S tests/face_flux -B build-face-flux -DCMAKE_PREFIX_PATH=/path/to/candidate/install
cmake --build build-face-flux
ctest --test-dir build-face-flux --output-on-failure
```

Use a CUDA or HIP installation of this candidate with Hypre enabled. Configure the `MPIEXEC_*`
CMake variables for the system's launcher.

Run the 27 modes below on 1, 2 and 4 ranks: 81 tests. The eight prescribed-inflow cases use 6³ cells, five
Tet4 each or one Hex8 with warped interior nodes. Each has inflow at x0, a do-nothing outlet at x1 and no-slip
walls, with the openings' areas given per node as the rectangular dual of the face grid.

| mode | checks |
|---|---|
| `{tet,hex}_{ddt,k}_scs` | assembled DDT or K, `useOpeningFluxSource = false`: the configuration where the outlet flux entered twice on DDT, and the inlet's not at all on K |
| `{tet,hex}_{ddt,k}_source` | `useOpeningFluxSource = true`, as ldp_fsi runs |
| `duct_forward`, `duct_reverse` | pressure-driven flow in a straight square duct, including a restart |
| `velocity_sweep` | compare shared and fresh velocity setups on Hex8 with z slip, then solve a zero component after a nonzero one |
| `pressure_setup_{tet,hex}` | the pressure solve's AMG setup kept until the matrix changes against one per solve, with a penalty that changes and BDF1 to BDF2; then a zero and a nonfinite right-hand side, and a new tolerance |
| `cavity_mask` | prescribed velocities on shared nodes, opening backflow coefficients and wall gradients |
| `tet_graph`, `tet_graph_diag` | pressure sparsity on a non-default stream, including a rank with no elements |
| `duct_{tet,hex}` | a square duct driven by the pressure between two openings, run to steady state on two meshes, against the exact flow rate |
| `duct_beta_node` | the duct with a beta per node, 0 upstream and 1 downstream: the flow rate of beta 0 everywhere |
| `first_step_{tet,hex}` | the first step's convection from a nonzero initial velocity |
| `cavity_{tet,hex}` | the Rhie-Chow bracket at prescribed velocities, `faceFluxRcSmoothMode` 0, 1 and 2, in a closed cavity |
| `failed` | a deliberately failed pressure solve (one GMRES iteration, an unreachable acceptance residual) returns -2, and the convergence check rejects it |
| `reject` | K with the legacy gradient, CG, `MARS_HYPRE_USE_DDT`, the face-flux convection without implicit advection, a beta per node of the wrong size or missing, each set on one rank only; and no outlet without a pin |

In the eight prescribed-inflow modes, every step checks:
- the pressure solve succeeds: a nonnegative return below the cap (`solveOneComponent` returns -2 on
  failure);
- every control volume balances to 1e-7 of the inflow (the cached balance, `lastFaceFluxDivMax`);
- independently of the openings' terms and of that balance, the inflow and the outflow agree with Uinf
  times the inlet's area to 1e-7, measured three ways: on the face flux itself (the net interior
  flux out of the inlet plane's control volumes, and into the outlet plane's, from
  `faceFluxDivergence`), and on the solved velocity at the eligible outlets (`u · A_b`).

The first step also passes the operator self-check, including the outlet rows.

## Pressure-driven square duct: the transient (`duct_forward`, `duct_reverse`)

Start with `check_duct` in `gpu.cu`. The two open ends have prescribed pressure and free
velocity. The other four faces have no slip, including their edges. Both ends use the
same opening condition. Reversing the pressure drop must reverse the flow. The backflow
coefficient is zero here to match the analytic boundary condition. The separate
`cavity_mask` test checks different coefficients on adjacent inflow and outflow nodes.

The duct is a unit cube with 12 Hex8 cells per direction. For density 1, kinematic
viscosity 0.1 and physical pressure drop ±0.1, the axial velocity starting from rest
satisfies the forced diffusion equation on the square cross-section. The analytical
discharge integrates the odd sine modes over that section. Compare it to the two
signed discharge measurements after 20 backward Euler steps of 0.02. Allow 10% for
space and time discretisation on this coarse grid. Require the two ends to agree
within 1e-7 and each corrected control-volume flux imbalance to stay below 1e-8.
Advance one further step from the saved fields and from the uninterrupted run.
The velocity, pressure and corrected face flux must agree within 1e-7.
This checks in-memory restart on the same partition with fixed boundary data.

## The steady duct, the first step and the cavity

**The steady duct** (`duct_tet`, `duct_hex`; 1 × 1 × 1, no inlet, a pressure at x0 and 0 at x1, Re 5) runs from rest to steady state
with the convection on the stored flux. Its flow rate is compared with White's series for a square
duct, `Q = 0.0351443 G / μ`:
- with `faceFluxBackflowBeta = 0` it approaches the exact rate from 8 to 16 cells: Hex8 from 2.1 % short
  to 0.4 % (the test asks for 1 % and an order of 1.5), Tet4 from 5.0 % to 3.0 % (4 % and 0.5);
- with 1 it stays 21 to 23 % short on both meshes (the test asks for more than 15 %), the momentum sink
  that the coefficient cures.

These runs use the Rhie-Chow bracket (`faceFluxRcScale = 1`) and one time step, 1/32, on every mesh. The
bracket is proportional to the time step, so the steady state depends on the step, on Tet4 strongly.
Without the bracket (scale 0, the default) the tets' pressure decouples node by node: the flow rate is
57 % short at 8 cells (step 1/32) and 77 % at 16 (1/64). With it, at 16 cells, Tet4 is 3.0 % short at a
step of 1/32 and 6.1 % at 1/64; Hex8 0.4 % and 0.5 %.

`faceFluxRcSmoothMode` 1 and 2 leave the walls' pressure gradient out of the bracket (here they agree).
With mode 1, at 16 cells, Tet4 is 1.6 % short at a step of 1/32, 5.4 % at 1/64 and 10.9 % at 1/128. The
product `faceFluxRcScale · dt` sets it: twice the scale at 1/64 gives the flow rate of 1/32 to 5 digits.
Four times at 1/128 diverges, so the scale cannot make up for any step. Hex8 is within 0.4 % at 1/64 and
1/128.

**The first step** starts from `u = (1, a (x - x0), 0)`, where `u · ∇v = a`: v must fall at the rate a
over the step, away from the boundary. Without `initFaceFluxFromVelocity` it does not change, which is
the control.

**The cavity** is closed and at rest, lid included, and starts from a linear pressure that nothing
balances: the exact answer is one constant pressure. The bracket's smooth half takes out the gradient
that `u**` carries, and `u**` carries none at a wall. In modes 1 and 2, which leave the walls' gradient
out, one step removes the pressure to 1e-6 of its range; mode 0 leaves more than 1e-2 of it, the control.
The test also compares the mask of the prescribed velocities with the walls on every local node, ghosts
included.
