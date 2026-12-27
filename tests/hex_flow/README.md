# Hex flow checks

The pump stepper runs on HEX8 meshes (`NSStepper<..., HexTag>`):
- exact sub-control volumes in the lumped mass;
- 2×2×2 Gauss convection and SUPG;
- the penalised projection.

Setup refuses an inverted or degenerate hex (`validateHexGeometry`). An element whose Jacobian
determinant at its centre or at a Gauss point, or one of whose sub-control volumes, is not finite and
positive raises `std::invalid_argument` on every rank. The kernels no longer leave such an element out
silently. Pressure stabilization: PSPG is tet-only; Bochev–Dohrmann is refused with the penalised
projection.

```sh
cmake -S tests/hex_flow -B build-hex-flow -DCMAKE_PREFIX_PATH=/path/to/candidate/install
cmake --build build-hex-flow
ctest --test-dir build-hex-flow --output-on-failure
```

Use a CUDA or HIP installation of this candidate with Hypre enabled. Configure the `MPIEXEC_*`
CMake variables for the system's launcher.

The mesh is a box of 6³ hexes with warped interior nodes: inflow at x0, a do-nothing outlet at x1,
no-slip walls. It runs the path ldp_fsi uses: Hypre, assembled DDT, divT gradient, implicit
convection, SUPG, and the penalised projection with β = 1/2.

| test | checks |
|---|---|
| `hex_flow_{1,2,4}` | six steps; on each, both pressure solves converge (a nonnegative return below the iteration cap: the solver returns -2 on failure) and the fields stay finite; the largest nodal divergence is no worse than twice that of the same stepper without the penalty (two separate checks; the largest divergence sits at the inlet's Dirichlet corners, which no projection changes) |
| `hex_failed_{1,2,4}` | a deliberately failed pressure solve returns -2, and the convergence check rejects it (a step of 1e-8, so the velocity solves succeed and the pressure's RHS is the inflow's divergence; at most 5 iterations, Jacobi for the pressure, an unreachable acceptance residual) |
| `hex_invalid_{1,2,4}` | one inverted hex, on one rank; setup refuses it on every rank |
| `hex_flow_ranks_{2,4}` | the kinetic energy after six steps equals the 1-rank value to 1e-6 (`tests/release/check_rank_value.py`) |

The shared NS solver's hex regressions are master's release tests (`ctest -L release`). They cover
the lumped mass, which now uses the exact hex sub-volumes.

## Shared projection interface

Use the same time loop for the cavity driver and for the conservative face-flux
examples. Choose one stepper header per translation unit. The legacy headers
both declare a global `NSStepper`. Include `mars_projection_flow.hpp` after it.
Set the stepper's boundary conditions and pressure solver before construction.

```cpp
mars::fem::ProjectionFlow flow(s, dt, nu, rho, CvfemKernelVariant::Tensor);
flow.start();
for (int i = 0; i < steps; ++i)
    if (!flow.step()) throw std::runtime_error("Linear solve failed");
```

The stepper owns the fields and must outlive the driver. Use a fixed positive
time step, kinematic viscosity and physical density. For prescribed initial
fields, call `startFromFields()` instead of `start()` after setting the owned
values and wall data. It exchanges halos before computing the first transport
flux. For restart use `resume(restore)`, where the callback restores the
fields, corrected flux and any time history, and returns success on each rank.
Run all these calls collectively. A failed linear solve stops all ranks.

See `../face_flux/gpu.cu` for the pressure-driven duct and `../slip_walls/gpu.cu`
for a nonzero initial field. The existing `NavierStokes` class also supports
`start()` and `step()`. It retains its own stabilisation and boundary treatment.

To replace one operation, derive a policy from `mars::fem::ProjectionOperators`
and pass an instance to `flow.step(ops)`. See `DuctOperators` in the duct test.
Prediction and diffusion run once per momentum sweep. Pressure and velocity
correction may repeat for additional correctors. The face-flux path then
updates transport with the pressure equation's effective time step divided by
density. Check its balance separately from the nodal velocity divergence.
The average-outlet solver retains its own coupled pressure correction.

Both nodal projection steppers use the same step order and keep fields, masks and
time history on the GPU. The host supplies sparse boundary lists, launches
operations and coordinates MPI and convergence checks. The nodal operator
policy assumes velocity and pressure share nodes. The [Q2/Q1 stepper](../q21/)
uses the same \`ProjectionFlow\` time loop with separate velocity and pressure
maps, boundary data and flux reconstruction.
