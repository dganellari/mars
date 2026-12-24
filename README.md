<p align="center">
  <img src="docs/assets/logo/mars-planet.png" width="120" alt="MARS logo: an adaptive octree planet">
</p>

<h1 align="center">M.A.R.S</h1>

<p align="center">
  <b>Mesh Adaptive Refinement for Supercomputing</b><br>
  <em>GPU-native adaptive meshes, finite-element assembly and compiler-generated high-order operators.</em>
</p>

<p align="center">
  <a href="https://opensource.org/licenses/BSD-3-Clause"><img src="https://img.shields.io/badge/License-BSD%203--Clause-blue.svg" alt="License"></a>
  <a href="https://mesh-adaptive-refinement-for-supercomputing-mars.readthedocs.io/en/latest/?badge=latest"><img src="https://readthedocs.org/projects/mesh-adaptive-refinement-for-supercomputing-mars/badge/?version=latest" alt="Documentation"></a>
</p>

**[Read the Full Documentation](https://mesh-adaptive-refinement-for-supercomputing-mars.readthedocs.io/en/latest/)**

MARS is an open-source, GPU-native mesh and assembly library for finite-element codes on 3D tetrahedral
and hexahedral meshes, running on NVIDIA and AMD GPUs. It provides the distributed mesh and the
building blocks to assemble and solve any finite-element discretization: DOF numbering, sparsity,
owned and ghost rows, halo exchange, and Krylov solvers. The space-filling-curve partitioning and the
element halo come from the cornerstone-octree library. MARS ships ready-made operators for Galerkin
finite elements (linear tetrahedra; high-order matrix-free, experimental) and for the control-volume
finite element method (CVFEM), which its Navier–Stokes solver uses.
The older serial and Kokkos backends also handle simplices up to dimension 4; they are
outside the GPU release checks. MARS uses C++20, with element type, floating-point
precision and SFC key type as template parameters.

The main features of MARS are:

1. GPU-native unstructured meshes — the mesh is built and stored on the device
   (CUDA / HIP), with no host round-trips after load. Built on the cornerstone-octree
   library.

2. Space-filling-curve (SFC) domain decomposition — elements are identified by their
   lowest SFC corner key and distributed across ranks by cornerstone.

3. GPU-native assembly — element → DOF map → CSR sparsity → assembled matrix, all on the device:
   write your own element kernels, or use the shipped Galerkin and CVFEM operators (several CVFEM
   kernel variants).

4. An incompressible Navier–Stokes solver for hexahedral meshes (CVFEM, projection
   method, Hypre BoomerAMG), validated on Poiseuille flow and the Taylor–Green vortex.

5. Distributed multi-rank execution via MPI, including a per-node halo for solver
   communication (GPU-aware MPI) on top of the cornerstone element halo.

6. GPU-native adaptive mesh refinement (mark → refine → rebuild → solution transfer):
   conforming Tet4 LEPP bisection and nonconforming Tet4/Hex8 refinement with hanging
   constraints. See [AMR](docs/AMR-Module.md) for supported inputs and validation.
   High-order matrix-free CVFEM operators remain experimental.

7. Lazy composition — adjacency, halo, and coordinate caches are built on first access
   to reduce GPU memory use and startup time.

The GPU backend runs on NVIDIA GPUs with CUDA and on AMD GPUs with HIP (tested on MI300A),
including the Navier–Stokes examples. The optional [structured Kokkos backend](docs/Structured-Kokkos.md)
is validated on CPU, NVIDIA and AMD. With the unstructured backend's mesh on the
device, libraries built on MARS can run further operations directly on the GPU without going
through the host.

## Releases & status ##

Latest release: **v0.2.0** — see [CHANGELOG.md](CHANGELOG.md) and
[release validation](docs/Release-0.2.0.md). For the stable /
experimental / unsupported breakdown (what to rely on and what is still under
development), read [KNOWN_LIMITATIONS.md](KNOWN_LIMITATIONS.md). The major version is
`0`, so the public API may change between minor releases.

## Downloading MARS and its dependencies ##

Clone the repository. MARS has no git submodules: CMake fetches cornerstone-octree at
configure time, and googletest when tests are enabled and no system googletest is found.
A plain clone is all you need:

`git clone https://github.com/dganellari/mars.git`

A network connection is required at configure time for the dependency fetch.

GPU build (the main use case; for AMD GPUs see the HIP build below). The unstructured backend is on
by default in a GPU build. This builds the library, the example
programs of the tutorials and the release checks; leave out `-DMARS_ENABLE_HYPRE=ON` if Hypre is
not installed (the Navier–Stokes examples and their checks then are not built):

```bash
cd mars
cmake -B build -DMARS_ENABLE_CUDA=ON -DCMAKE_CUDA_ARCHITECTURES=90 \
      -DMARS_ENABLE_FEM_EXAMPLES=ON -DMARS_ENABLE_HYPRE=ON
cmake --build build -j
```

HIP build for AMD GPUs (MI300A is `gfx942`). It builds the same example programs and release checks
as the CUDA build; add `-DMARS_ENABLE_HYPRE=ON` for the Navier–Stokes ones, which need Hypre built for
HIP (see below). Use a C++20 host compiler (GCC 13 on Beverin), passed explicitly if the system `g++`
is older:

```bash
cd mars
cmake -B build -DMARS_ENABLE_HIP=ON -DHIP_GPU_ARCHITECTURES=gfx942 -DMARS_ENABLE_FEM_EXAMPLES=ON \
      -DCMAKE_C_COMPILER=gcc -DCMAKE_CXX_COMPILER=g++
cmake --build build -j
```

On AMD, MARS runs its reductions (sums, norms, counts) with its own kernels: through rocPRIM, which
Thrust uses on AMD, each one compiles into about 130 kernels, and the Navier–Stokes drivers took over
an hour to build. `-DMARS_HIP_ROCPRIM_REDUCTIONS=ON` uses rocPRIM instead. NVIDIA builds always use
Thrust.

With Cray MPICH, multi-rank runs need GPU-aware MPI, and on MI300A also its on-node GPU IPC turned
off; without either, the ranks crash in the first domain sync. The release checks set these
themselves:

```bash
export MPICH_GPU_SUPPORT_ENABLED=1 MPICH_GPU_IPC_ENABLED=0
```

If no Hypre built for HIP is installed, Hypre 2.33 builds for MI300A with ROCm 7.2 given two extra
settings: HIP code at C++17 (rocPRIM needs it), and HIP's own warp-sync functions off (Hypre defines
its own `__syncwarp`). Keep rocRAND on: built without it, Hypre 2.33 still calls its rocRAND wrapper,
and programs that link the library fail with `undefined reference to hypre_CurandUniform`. Then
point MARS at it with `HYPRE_DIR`:

```bash
git clone --depth 1 -b v2.33.0 https://github.com/hypre-space/hypre.git
cmake -S hypre/src -B hypre-build -DCMAKE_INSTALL_PREFIX=$PWD/hypre-install -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_C_COMPILER=gcc -DCMAKE_CXX_COMPILER=g++ -DBUILD_SHARED_LIBS=ON \
      -DHYPRE_ENABLE_HIP=ON -DCMAKE_HIP_ARCHITECTURES=gfx942 -DHYPRE_ENABLE_GPU_AWARE_MPI=ON \
      -DCMAKE_HIP_STANDARD=17 -DCMAKE_HIP_FLAGS=-DHIP_DISABLE_WARP_SYNC_BUILTINS \
      -DHYPRE_ENABLE_ROCRAND=ON -DHYPRE_ENABLE_ROCSOLVER=OFF
cmake --build hypre-build -j && cmake --install hypre-build
export HYPRE_DIR=$PWD/hypre-install
```

The Poiseuille example reads an Exodus mesh, which needs netCDF. If none is installed, netCDF-C
builds on an installed HDF5 (here the one of the environment, under `$HDF5_ROOT`):

```bash
git clone --depth 1 -b v4.9.3 https://github.com/Unidata/netcdf-c.git
cmake -S netcdf-c -B netcdf-build -DCMAKE_INSTALL_PREFIX=$PWD/netcdf-install -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_C_COMPILER=mpicc -DHDF5_ROOT=$HDF5_ROOT -DNETCDF_ENABLE_DAP=OFF -DNETCDF_ENABLE_BYTERANGE=OFF \
      -DNETCDF_ENABLE_NCZARR=OFF -DNETCDF_ENABLE_PLUGINS=OFF -DNETCDF_ENABLE_LIBXML2=OFF \
      -DNETCDF_ENABLE_EXAMPLES=OFF -DNETCDF_ENABLE_TESTS=OFF -DNETCDF_ENABLE_UNIT_TESTS=OFF
cmake --build netcdf-build -j && cmake --install netcdf-build
export NETCDF_DIR=$PWD/netcdf-install
```

CPU-only build. This builds the core library; the unstructured backend needs CUDA or HIP:

```bash
cd mars
cmake -B build
cmake --build build -j
```

### Checking your build

Run the release checks after every build, before you use MARS for your own work. They take
about five minutes and catch a broken build, MPI setup or GPU setup. A CUDA or HIP build with the FEM examples
(the GPU builds above; tests are on by default) registers them; they run the documented drivers
end to end on meshes generated at test time, plus the shipped Poiseuille mesh:

```bash
cd build
ctest -L release
```

Every test must pass, on NVIDIA and AMD GPUs: 44 tests with Hypre and netCDF, 42 with Hypre but
without netCDF (the Poiseuille checks read an Exodus mesh), 37 without Hypre.

They check that hex and tet assembly give the same matrix and RHS norms on 1 rank and on N
ranks (`-DMARS_RELEASE_TEST_RANKS=N`, default 4), that the CVFEM Poisson solve and the P1 Poisson
example `mars_ex1_poisson` reach the expected maximum on 1 and N ranks, and that the high-order
matrix-free operator passes its gates on one GPU and on N ranks. With `-DMARS_ENABLE_HYPRE=ON`
they also run the Navier–Stokes examples: the lid-driven cavity, the generated channel and the
periodic Taylor–Green vortex must give the same result on 1 and on N ranks, the Taylor–Green
kinetic energy must follow the viscous decay, and, with netCDF, the Poiseuille channel must match
the analytic parabola (the tutorial's 1500-step validation, on 1 and N ranks). They need python3
with numpy and an MPI launcher, and take about five minutes on one GPU node. ctest starts every GPU run through the MPI launcher
CMake found (`mpiexec`, or `srun` on Slurm), so on a Slurm cluster either run ctest inside an
allocation:

```bash
salloc -A <account> -N 1 -t 00:30:00      # add the partition/GPU flags your site needs
ctest -L release -V
```

or let srun read your account from the environment and run ctest from the login node:

```bash
SLURM_ACCOUNT=<account> ctest -L release
```

or give the launcher your site's flags once at configure time:

```bash
cmake -B build -DMPIEXEC_EXECUTABLE=$(which srun) \
  "-DMPIEXEC_PREFLAGS=--account=<account>;--time=00:10:00;--nodes=1"
```

The drivers pick GPU `rank % deviceCount` themselves.

To use MARS from another CMake project, install it and point `CMAKE_PREFIX_PATH` at the
install prefix (see `examples/usage_from_external_cmake_project/`). The install holds the core
library and the mesh headers; the FEM and solver headers (`fem/`, `solvers/`) are not installed
yet, so code that uses the Navier–Stokes solver builds inside the source tree, like the examples:

```bash
cmake --install build --prefix <prefix>
```

```cmake
find_package(Mars REQUIRED)
target_link_libraries(my_app PRIVATE Mars::mars)
```

## MARS Kokkos requirements ##

The Kokkos backend (structured meshes, off by default) depends on the Kokkos and Kokkos
Kernels libraries. The unstructured GPU backend does not need Kokkos. The serial and Kokkos backends,
not re-tested for v0.1, also handle simplices up to dimension 4.

MARS finds Kokkos if it is installed on your system, standalone or as part of Trilinos. It
looks for KOKKOS_DIR or TRILINOS_DIR in the environment: with Trilinos it takes Kokkos from
$TRILINOS_DIR, otherwise it looks for Kokkos and Kokkos Kernels at $KOKKOS_DIR.

Use -DMARS_ENABLE_KOKKOS=ON to enable it. For more details check CMakeLists.txt.

The default when compiling MARS with Kokkos without specifying any other CMake flag is the
Kokkos/OpenMP execution space. Kokkos should also be compiled with OpenMP support. Otherwise the
default is the serial execution space.

To compile for CUDA the CMake flag MARS_ENABLE_CUDA=ON must be set. An example would be:
```
cmake -DCMAKE_VERBOSE_MAKEFILE=ON -DCMAKE_BUILD_TYPE=Release -DMARS_ENABLE_KOKKOS=ON -DMARS_ENABLE_CUDA=ON -DMARS_ENABLE_UNSTRUCTURED=OFF ..
```

If compiled for CUDA then Kokkos should also be compiled with CUDA (Kokkos_ENABLE_CUDA=ON) and CUDA_LAMBDA (Kokkos_ENABLE_CUDA_LAMBDA=ON) support.

## Unstructured Mesh Support ##

MARS supports GPU-native unstructured meshes through the Cornerstone library: the mesh is
partitioned along a space-filling curve (SFC) and managed on the GPU, on one rank or many.

### Key Features

- **GPU-Native Architecture**: All data structures live in device memory (`DeviceVector` via Cornerstone)
- **SFC-Based Partitioning**: Elements identified by space-filling curve keys and distributed along the curve
- **Lazy Composition**: Components (adjacency, halo, coordinates) allocated on demand to reduce GPU memory use
- **Thrust Algorithms**: CSR building, sorting, and reductions use GPU Thrust primitives
- **MPI Integration**: Multi-rank support via Cornerstone domain decomposition
- **Element Support**: Tetrahedra and hexahedra (triangle/quadrilateral tags exist but are not implemented yet)

### Quick Start

```cpp
#include "domain.hpp"

// Create GPU-native unstructured domain (read + partition + cstone sync).
// Template params: <ElementTag, RealType, KeyType, AcceleratorTag>.
ElementDomain<HexTag, double, uint64_t, cstone::execution::Gpu> domain("mesh_dir", rank, numRanks);

// Components built lazily on first access (all device-side):
const auto& offsets = domain.getNodeToElementOffsets();   // builds adjacency (CSR)
domain.cacheNodeCoordinates();                            // caches decoded coords
const auto& d_x = domain.getNodeX();                      // SoA node coordinates
const auto& d_conn = domain.getElementToNodeConnectivity(); // local node IDs per element
const auto& d_owner = domain.getNodeOwnershipMap();       // 1 = owned, 0 = ghost
```

### Build Configuration

Unstructured support:
- Needs `-DMARS_ENABLE_CUDA=ON` or `-DMARS_ENABLE_HIP=ON`; `MARS_ENABLE_UNSTRUCTURED`
  is then ON by default
- Cornerstone is fetched automatically if not found on the system

Example CMake command for unstructured with CUDA:

```bash
cmake .. \
  -DMARS_ENABLE_KOKKOS=OFF \
  -DMARS_ENABLE_CUDA=ON \
  -DMARS_ENABLE_TESTS=ON \
  -DMARS_ENABLE_UNSTRUCTURED=ON \
  -DMARS_ENABLE_FEM_EXAMPLES=ON \
  -DCMAKE_CUDA_ARCHITECTURES=90
make -j
```

`CMAKE_CUDA_ARCHITECTURES` is device-specific: 90 for GH200/H100, 80 for A100.

The block above already enables `MARS_ENABLE_FEM_EXAMPLES`, needed for the
CVFEM / FEM example drivers (Poisson, CVFEM assembly, the high-order
matrix-free tests). Other optional add-ons:

- `-DMARS_ENABLE_HYPRE=ON` — Hypre BoomerAMG. The Navier–Stokes examples
  (`mars_poiseuille_flow`, `mars_tgv`, `mars_lid_driven_cavity`) are built only with it.
- netCDF, when CMake finds it (pkg-config, or the `NETCDF_DIR` / `NETCDF_ROOT` environment
  variable), enables reading Exodus meshes such as the Poiseuille tutorial mesh. Without it
  the binary mesh directory format still works.
- `-DMARS_ENABLE_ADIOS2=ON`, `-DMARS_ENABLE_VTK=ON` — extra I/O backends.

See `cmake/MarsOptions.cmake` and `cmake/MarsDependencies.cmake` for the full
option list.

### Documentation

The [documentation](https://mesh-adaptive-refinement-for-supercomputing-mars.readthedocs.io/en/latest/)
has a quickstart, tutorials for v0.2.0 and reference pages:

**Getting started & tutorials**

- **[Quickstart](https://mesh-adaptive-refinement-for-supercomputing-mars.readthedocs.io/en/latest/Quickstart/)** - Clone, build, generate a mesh, run your first GPU assembly
- **[Poiseuille Channel Flow](https://mesh-adaptive-refinement-for-supercomputing-mars.readthedocs.io/en/latest/poiseuille_tutorial/)** - Incompressible Navier–Stokes, from the mesh to the validated result and weak scaling to 256 GPUs
- **[Taylor–Green Vortex (periodic)](https://mesh-adaptive-refinement-for-supercomputing-mars.readthedocs.io/en/latest/periodic_tgv_tutorial/)** - Periodic boundaries, one unknown per periodic point on any number of GPUs
- **[High-Order Matrix-Free Operator](https://mesh-adaptive-refinement-for-supercomputing-mars.readthedocs.io/en/latest/Matrix-Free-Tutorial/)** - The experimental high-order CVFEM operator apply on one and many GPUs, with weak scaling of its p = 1 apply to 2048 GPUs

**Reference**

- **[FEM Assembly](https://mesh-adaptive-refinement-for-supercomputing-mars.readthedocs.io/en/latest/FEM-Assembly/)** - Mesh → DOF map → sparsity → assembled CSR (GPU-native)
- **[CVFEM Kernels (GPU)](https://mesh-adaptive-refinement-for-supercomputing-mars.readthedocs.io/en/latest/CVFEM-Kernels/)** - Assembly kernel variants
- **[Known limitations](KNOWN_LIMITATIONS.md)** and **[Changelog](CHANGELOG.md)**

### Implementation Details

The unstructured backend uses:
- **Lazy initialization** for memory efficiency (adjacency, halo, coordinates built on demand)
- **SFC keys as connectivity** for sparse global element identification
- **Thrust-based CSR** building via `sort_by_key`, `reduce_by_key`, `exclusive_scan`
- **Lowest SFC corner** representation (not centroids) for element identification

For more details, see the `backend/distributed/unstructured` directory and its testsuite.

# Contributors
Ganellari Daniel, Zulian Patrick, Ramelli Dylan and Rovi Gabriele.

Everyone who has committed to MARS since 2018:
[contributors graph](https://github.com/dganellari/mars/graphs/contributors?from=2018-06-01)
(GitHub's default view shows only the last three months).

# License
The software is released with NO WARRANTY and it is licensed under [BSD 3-Clause license](https://opensource.org/licenses/BSD-3-Clause)

# Copyright
Copyright (c) 2015 ETH-Z Eidgenössische Technische Hochschule Zürich, Institute of Computational Science - USI Università della Svizzera Italiana

## Cite MARS ##

If you use the MARS Serial backend please use the following bibliographic entry

```
#!bibtex

@misc{mars_serial,
    author = {Zulian, Patrick and Ganellari, Daniel and Rovi, Gabriele and Ramelli, Dylan},
    title = {{MARS} - {M}esh {A}daptive {R}efinement for {S}upercomputing. {G}it repository},
    url = {https://github.com/dganellari/mars},
    year = {2018}
}
```

If you use the MARS Distributed backends (Kokkos, AMR and Unstructured) please use the following bibliographic entry


```
#!bibtex

@misc{mars_distributed,
    author = {Ganellari, Daniel and Zulian, Patrick and Rovi, Gabriele and Ramelli, Dylan},
    title = {{MARS} - {M}esh {A}daptive {R}efinement for {S}upercomputing. {G}it repository},
    url = {https://github.com/dganellari/mars},
    year = {2018}
}
```
