# Q2/Q1 projection tests

The [test driver](../../examples/distributed/unstructured/mars_q21_test.cu)
advances two flows on a fixed, deformed cube of 6³ hexahedra. It uses quadratic
velocity and linear pressure, a time step of 0.01 and kinematic viscosity 0.1.
The first flow has time-dependent boundary velocities (ABC flow). The second
has stationary no-slip walls.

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
kinetic energy in the closed cube. The two- and four-rank runs repeat both
flows with owner-based, direct and overlapped halo exchange.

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
