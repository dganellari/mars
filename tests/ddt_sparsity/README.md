# Tet4 DDT sparsity checks

`buildDDTSparsityTet` sizes its scratch exactly: a counting pass, a scan, then the pairs. The dense
layout it replaced, `(MARS_DDT_TET_MAX_OTHERS + 1)²` slots per node, stays behind `MARS_DDT_TET_DENSE=1`
for comparison.

The three tests run at 1, 2 and 4 ranks. Each rank builds a mesh of its own, and with several ranks the
last one is empty; one node in seven has no DOF. They check that:
- both layouts give the same row pointers, columns and diagonal positions;
- these equal a reference built on the host;
- with `MARS_SETUP_MEM=1`, whose memory probe and checksum reduce over all ranks, a rank without columns
  takes part and contributes zeros. Were it to skip the reduction, the test would time out.

```sh
cmake -S tests/ddt_sparsity -B build-ddt-sparsity -DCMAKE_PREFIX_PATH=/path/to/candidate/install
cmake --build build-ddt-sparsity
ctest --test-dir build-ddt-sparsity --output-on-failure
```

Use a CUDA or HIP installation of this candidate with MPI enabled. Configure the `MPIEXEC_*` CMake
variables for the system's launcher.
