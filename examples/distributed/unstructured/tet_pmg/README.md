# A cell-wise Poisson solve on tetrahedra

This driver solves `−Δu = 2` on the unit cube subdivided into affine tetrahedra. Temperature is zero on the two faces perpendicular to x. The other four faces are insulated. The exact temperature `u = x(1−x)` lies in the degree-three space. The driver integrates the load separately and checks both the nodal error and the assembled residual at free nodes.

The degree-three element kernel takes modal coefficients. The solver stores nodal copies so that a shared node can be identified across elements. On input it maps nodal values with the inverse Vandermonde matrix. On output it maps the element residual with the transpose of that inverse. The element apply requires only local data. The preconditioner sums shared copies using the generated tetrahedral DSS; adjacent ranks exchange their boundary layers through MPI. The GPU driver supplies device buffers directly to MPI.

A V-cycle uses two Chebyshev smoothing steps, restriction to degree one, three BoomerAMG cycles on the distributed linear tetrahedral matrix, prolongation, and two smoothing steps in reverse order. Restriction is the transpose of barycentric interpolation. The driver checks the coarse element matrix against the projected fine operator for all six tetrahedra in a cube. The outer iteration uses flexible conjugate gradients.

## Running the example

Build the target `mars_marsir_tet_solve` in a CUDA build with unstructured examples, MPI, MARSIR and hypre enabled. The arguments are the number of cells per side, an optional directory containing the three generated PTX files, and an optional odd number of timed solves. At least one z layer per rank is required. The native test uses CUDA-aware MPI and one GPU per MPI rank. The configured kernel directory is the default.

```sh
mpiexec -n 4 mars_marsir_tet_solve 8
```

The CPU check builds the diffusion and both DSS kernels from the same MARSIR operations using LLVM/MLIR 19. Set `MARSIR_LLVM` to the LLVM installation prefix and `HYPRE_PREFIX` to the CPU hypre installation built with the same MPI as `mpicxx`. Set `MARSIR_MIR_OPT` if `mir-opt` is outside its default build tree. From this directory run

```sh
./build_host.sh ./tet_solve_host
mpiexec -n 4 ./tet_solve_host 8
```

With three timed solves the driver performs one initial solve, then reports the median of the three maximum-rank wall times. Mesh generation, coarse setup and verification are outside that timer. The printed residual is the maximum absolute assembled free-node residual divided by the maximum absolute assembled free-node load.
