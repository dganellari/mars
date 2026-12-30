# Q2/Q1 projection tests

The [test driver](../../examples/distributed/unstructured/mars_q21_test.cu)
advances two flows on a fixed, deformed cube of 6³ hexahedra. It uses quadratic
velocity and linear pressure, a time step of 0.01 and kinematic viscosity 0.1.
The first flow has time-dependent boundary velocities (ABC flow). The second
has stationary no-slip walls.

## Use the shared flow driver

The [Hex8 examples](../hex_flow/README.md#shared-projection-interface) and
Q2/Q1 use `mars::fem::ProjectionFlow`. The time loop is the same. Q2/Q1
has 27 velocity nodes and 8 pressure nodes per element, so it supplies
its own transport, pressure projection and halo maps.

```cpp
using namespace mars::fem;
q21::Projection solver(mesh, exchange, dt, nu);
q21::Stepper stepper(solver, u, q, lift, work);
ProjectionFlow flow(stepper);
flow.startFromFields();
for (int i = 0; i < steps; ++i) {
    set_boundary(lift, (i + 1) * dt);
    if (!flow.step()) throw std::runtime_error("Projection failed");
    // The current fields are stepper.velocity() and stepper.pressure().
}
```

Keep the solver, mesh, exchange and buffers alive throughout the loop.
`u`, `lift` and `work` are distinct `q21::Buffer<>` objects of size
`3 * mesh.n`. The kinematic pressure `q` has size `mesh.m`. Each step swaps
the roles of the velocity buffers without copying their contents.

Set the owned initial velocity and pressure before `startFromFields()`.
This copies the owners' values to the ghosts and projects the velocity.
Use `start()` if the ghosts are already current. For a restart, use
`resume(restore)` on a fresh driver. The callback restores both fields,
including ghosts, and returns success on each rank. Resume skips the
initial projection.

This implementation assumes a fixed mesh with prescribed velocity on the
whole boundary. The application's `set_boundary` fills the next boundary
velocity on all copies and sets the interior of `lift` to zero.

## Optional pressure preconditioner for boxes

For a fixed, axis-aligned box with prescribed boundary velocity, call
these methods on every rank before starting the flow. This example uses
the settings tested on the 64³ unit cube.

```cpp
solver.set_pressure_box({{0., 0., 0.}, {1., 1., 1.}, 16});
solver.set_pressure_sweeps(4);
```

Supply the same physical bounds and number of auxiliary cells per axis
(1–32) on every rank. The interior hexahedra can be deformed. Enabling
the box leaves the sweep count unchanged. Without either call the solver
uses eight polynomial sweeps with an exchange between sweeps.

With the auxiliary grid, each rank smooths locally. The local diagonal
divided by the assembled diagonal gives the share of a shared row used for
the residual and correction. A second correction addresses long-wavelength
errors. Each owner restricts its integrated residual by the transpose of
trilinear interpolation. Ranks exchange partial sums in pairs until each
has the complete grid. If the rank count is not a power of two, extra
ranks contribute before the paired rounds and receive the result
afterwards. Each rank uses cosine transforms to solve a Neumann problem
on the auxiliary grid, omitting the constant mode. One fine-grid pressure
exchange combines the corrections. GMRES still checks the original
projection equation.

## Optional local momentum sweeps

By default the momentum preconditioner exchanges shared velocities three
times in four sweeps. To sweep locally, call
`solver.set_local_momentum_sweeps(8)` on every rank before stepping.
Use the same count on all ranks, at least two.
Each rank weights its correction by its share of the assembled momentum
diagonal. One exchange sums the corrections at shared velocity nodes.

With the pressure box settings above, we compared the default with
4, 6, 8, 12 and 16 local sweeps on the deformed 64³ cube. Eight gave
the shortest median step time for both flows on 1–32 GH200 GPUs.
Smaller cubes often ran faster with fewer sweeps. Compare complete step
times because the GMRES iteration count can change. The momentum
equation, stopping test and pressure settings stay the same.

## Optional one-reduction Arnoldi step

Call `solver.set_arnoldi_norm(q21::ArnoldiNorm::gram)` on all ranks to
try one global sum per Arnoldi step in both GMRES solves. The default
uses two. The single sum includes the dot products of the newest basis
vector with the preceding vectors and itself. These give the second
orthogonalization correction without a second exchange.

If the basis loses orthogonality or the norm estimate risks cancellation,
the solver recomputes the second projection explicitly. The existing
norm retry remains available. `solver.norm_retries()` counts the extra
reductions. GMRES still checks the true residual before accepting a solve.
The pressure grid sum and shared-node exchanges are unchanged.

## Run on a CPU

From the repository root, use CMake 3.22 or later, a C++20 compiler and MPI.
The standalone build compiles the CPU path of the driver without CUDA.

```sh
cmake -S tests/q21 -B build-q21 -DCMAKE_BUILD_TYPE=Release
cmake --build build-q21
ctest --test-dir build-q21 -L q21 --output-on-failure --no-tests=error
```

## Run on GPUs

In an existing CUDA build of MARS, enable MPI, unstructured meshes, FEM
examples and tests. Use a GPU-aware MPI launcher and one GPU per rank.
The full suite needs four GPUs. Set `MPIEXEC_EXECUTABLE` and
`MPIEXEC_PREFLAGS` at configure time if the system requires a specific launcher
or binding options.

```sh
cmake --build build --target mars_q21_test
ctest --test-dir build -L q21 --output-on-failure --no-tests=error
```

## What the tests check

Each run compares the initial projection and four time steps against the
same reference fields. The maximum absolute errors in velocity and pressure
must each stay below 1e-9. The driver also checks ownership, boundary values,
pressure drift, local mass balance, transport of a constant and decay of
kinetic energy in the closed cube. The pressure solve checks its explicit
residual against the tighter of the original absolute-plus-relative tolerance
and 1e-12 times the initial residual. This preserves the accuracy of the
projection as the velocity decays.

The driver also checks projection at small
velocity, restarts the no-slip case halfway through and rejects a net
outflow through the closed boundary. Multi-rank runs repeat both flows
with owner-based, direct and overlapped halo exchange. The direct test
checks the box preconditioner with both the default momentum sweeps and
four local sweeps against the same reference fields. It also tests the
grid sum and inverse and rejects inconsistent grid sizes.
It also runs both flows with eight local sweeps and the one-reduction
step. Separate checks cover a partially filled tile, a restart, a
nearly dependent direction and an exact zero residual.

CTest registers 1, 2 and 4 ranks. For a larger CPU check, run
`mpiexec -n 8 build-q21/mars_q21_test tests/q21/cube6.bin` from the
repository root. The driver accepts powers of two up to 32 ranks.

## Reference data

`cube6.bin` contains fields from an independent CPU calculation using
assembled sparse matrices and direct LU solves. It stores ABC flow first,
then the no-slip flow. Each case starts with the projected velocity followed
by four pairs of velocity and pressure fields. The driver sets the initial
pressure analytically.

Each velocity field contains three consecutive 13³ arrays in x, y, z
component order. Each pressure field contains one 7³ array. The z index
varies fastest, then y, then x. The file contains 68,654 little-endian
64-bit floating-point values without a header. CMake verifies its SHA-256
checksum at configure time.

## Experimental momentum correction on fixed cubes

Build the optional `mars_q21_bench` target with the same configuration as
`mars_q21_test`. The standalone host build in this directory also provides
that target. The CUDA benchmark expects Slurm placement and GPU-aware MPI.
Use 1, 2, 4 or 8 ranks, a cube size divisible by four from 4 through 64,
and a separate writable reference prefix for each mesh, flow and run type.
For example, from a host build directory:

```sh
mpiexec -n 1 ./mars_q21_bench ref16 16 wall scale write
mpiexec -n 8 ./mars_q21_bench ref16 16 wall scale read
```

The first run writes the final state to `ref16-4.bin`. The second checks
each configuration against it. Use `abc` for moving boundary velocities.
Use `long` in both commands for 128 steps and five reference checkpoints.
The one-rank run always uses eight local sweeps. On multiple ranks the four
arms in the log are

0. Eight local sweeps without a coarse momentum correction.
1. Six local sweeps after a coarse correction using atomic restriction.
2. The same correction with tensor-product restriction.
3. Six local sweeps on the original residual, concurrently with the tensor
   correction on CUDA. Add the weighted coarse result after both finish.

For each arm take the median of the second time in `BLOCK` for rounds
1 through 8 and divide by four steps. Round 0 is cold and round 9 adds
synchronization for profiling. The last two arms differ in both the
preconditioner and the execution schedule.

The tensor kernel groups rank-local nodes into logical 8×8×8 patches.
Each block contracts along the three axes before adding eight corner
values for one velocity component. Two Jacobi sweeps from zero need
only one layer of neighbouring coarse right-hand sides. Setup still
replicates the coarse matrix and builds a rank mask. This experiment
requires a fixed logical cube with prescribed boundary velocity.
The standalone eight-rank test `mars_q21_patch_parity` checks the result
against full assembly on three synthetic partitions.
