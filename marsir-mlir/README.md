# marsir-mlir — the `mir` MLIR dialect (MARSIR Stage 2)

The **real MLIR** path for MARSIR: an out-of-tree MLIR dialect that lowers
high-level FEM operators down to the GPU / tensor-core level, i.e.

```
mir  →  linalg  →  gpu / nvgpu (tensor-core MMA)  →  nvvm  →  PTX
```

This is distinct from `marsir-compiler/` (the Python source-to-source emitter).
That one emits CUDA/HIP *text*; this one is a genuine compiler dialect with
lowering passes. Requires LLVM/MLIR (here: Homebrew `llvm` = MLIR 19.1.7).
The full walkthrough, with the why behind every mechanism, is
`internal-notes/marsir_full_tutorial.md`.

## Build

```bash
cmake -G Ninja -B build \
  -DMLIR_DIR=$(brew --prefix llvm)/lib/cmake/mlir \
  -DLLVM_DIR=$(brew --prefix llvm)/lib/cmake/llvm \
  -DCMAKE_BUILD_TYPE=Release
ninja -C build mir-opt
```

Or inside the MARS build (it finds Homebrew LLVM, or set `MARS_MARSIR_LLVM`):

```bash
cmake -B build -DMARS_ENABLE_TESTS=ON -DMARS_BUILD_MARSIR_COMPILER=ON
cmake --build build --target marsir_compiler     # mir-opt in build/marsir-mlir
cmake --build build --target marsir_kernels      # regenerate into build/marsir-kernels, compare
ctest --test-dir build -L marsir-host            # references and host checks, no MLIR needed
ctest --test-dir build -L marsir-emu -j8         # emulator gates, with and without TSan
ctest --test-dir build -L marsir-regen           # every kernel byte for byte (test/check_generated.py)
```

`marsir-gpu` (BP driver solves, GPU build with `MARS_ENABLE_MARSIR`) runs on the cluster. The
CMake build writes only into the build tree; the scripts called by hand still write into
`generated/`. Tool paths come from `test/marsir_paths.py` (environment overrides listed there).

## The dialect (`include/mir/MirOps.td`)

- `mir.contract %u, %M {axis}` — the 1D sum-factorization contraction atom
  (Btil/Dtil/D/W along one axis).
- `mir.flux ins(...) { region }` + `mir.yield` — the authored pointwise flux
  (the D of B^T·D·B), region-carrying.
- `mir.simplex_contract` — the ragged collapsed-tet sweep
  (`r <= D - p - q` bounds, 4-D per-(p,q) factor table).
- `!mir.block<shape, p, deformed, batch>` type + `mir.bind` / `mir.unbind`
  with an `unbind(bind(x)) -> x` folder.
- `mir.dss` — direct stiffness summation on element-local hex vectors, on the
  tables of MARS's `UnstructuredTopology` (the cell-wise solver's assembly), with an
  optional `epilogue` region per copy (sum, Dirichlet, counted, inputs) that yields
  per-copy results and terms reduced into per-element partials (e.g. Jacobi + dots).
- `mir.cellwise` — a per-copy map over element-local vectors with reductions (the
  Krylov vector updates and their dot products), optionally with a Dirichlet flag.
- `mir.interpolate` — `M (x) M (x) M` per element (the p-multigrid transfers).

## Passes (all in `mir-opt`)

| pass | file | what it does |
|---|---|---|
| `--convert-mir-to-linalg` | `lib/LowerMirToLinalg.cpp` | contract -> `linalg.matmul` (axis-0 unfold) or `linalg.generic` reduction; flux -> all-parallel generic; simplex -> `scf.for` + iter_args |
| `--mir-hoist-transfer-pairs` | `lib/HoistTransferPairs.cpp` | loop-invariant transfer_read/write pair -> loop-carried iter_arg (the v4 accumulator registerization; upstream hoisting declines on aliasing); `assume-zero-init` option |
| `--mir-lower-copies` | `lib/LowerCopies.cpp` | `memref.copy` -> plain `scf.for` loops (strided copies otherwise lower to a memrefCopy host-runtime call, illegal in GPU kernels) |
| `--mir-warp-wrap` | `lib/WarpWrap.cpp` | wraps innermost `scf.parallel` bodies in `vector.warp_execute_on_lane_0` (lane = `gpu.lane_id`) + hoists uniform code out so boundary writes can distribute |
| `--mir-lower-cellwise` | `lib/LowerCellwise.cpp` | mir.block_sum / mir.block_skeleton (block-structured DSS) -> flat item loops, 32 items per element, the hand bodies' summation order; mir.cellwise -> one per-copy phase per element; mir.dss -> per-element `scf.parallel` phases (own copies, face pairs, edge/corner stars, write-back), the hand kernel's summation order; reference-hex tables from MARS's `mars_cellwise_hex.hpp` as constant globals |
| `--mir-cellwise-schedule` | `lib/CellwiseSchedule.cpp` | the schedule for small elements (low degree): bufferized single-element operator -> element loop, U staged in / Y out of shared memory, short loops unrolled, one phase per linalg op with fills fused into reductions and register blocking (a short parallel dimension an input does not depend on runs inside the thread), temporaries as scratch |
| `--mir-fuse-phases` | `lib/FusePhases.cpp` | a phase joins the earliest earlier phase with the same iteration space whose shared accesses are all same-point (lane-local), moving past phases it does not conflict with; then reduction loops over the same range are fused, stored values are forwarded in registers and unread scratch is dropped |
| `--mir-warp-per-element` | `lib/WarpPerElement.cpp` | element loop -> groups of L lanes, G elements per block, grid-stride over the groups (last block masked); N-D phase loops -> lane-cyclic `scf.for`; reductions -> per-lane folds + xor-shuffle tree in the group; `gpu.barrier` between phases that share a buffer; scratch packed by liveness into one shared buffer per type (one element per block with 1-D scratch: one buffer each); launch shape on the function |
| `--mir-noalias-descriptors` | `lib/NoaliasDescriptors.cpp` | after the NVVM lowering: the data pointers of a `{mir.noalias}` kernel's memref arguments get `llvm.noalias`, and `llvm.readonly` when provably never written, so read-only buffers load as `ld.global.nc` (the lowering drops argument attributes) |
| `--mir-warp-distribute` | `lib/WarpDistribute.cpp` | lane-distributes warp regions via upstream VectorDistribution patterns (shipped in MLIR 19 but unexposed) + `WarpOpContractToMma`: bridges m8n8k4 f64 `vector.contract` to `nvgpu.mma.sync` on per-lane DMMA fragments |

## Pipelines / PTX scripts

All emit **real sm_90 PTX via LLVM's NVPTX backend** — no CUDA toolkit
anywhere; a Mac laptop produces deployable PTX. `test/extract_ptx.py` pulls
the PTX out of the `gpu.binary` attribute and asserts DMMA instructions are
present.

| script | what it builds |
|---|---|
| `run_dmma_pipeline.sh` | `mir.contract` -> `nvvm.mma.sync` end to end (`-q` counts the mmas) |
| `make_ptx.sh` | v1 sweep kernels -> `generated/sumfac_sm90.ptx` + `sumfac_batched_sm90.ptx` |
| `make_ptx_v4.sh` | the production sweep schedule: tile+vectorize -> `--mir-hoist-transfer-pairs` -> convert-vector-to-gpu *before* outlining -> `sumfac_batched_v4_sm90.ptx` |
| `make_ptx_v5.sh` | v5 experiment (zero-init + 8 warps/block; measured no-gain) |
| `test/hl_gpu_pipeline.py p --cellwise` | the operator from the same spec with the small-element schedule -> `hl_cellwise_p{p}_sm90.ptx` (the p-multigrid's p = 3 and 1 operators); `--emulate` checks it against the Knaus oracle |
| `make_ptx_full.sh [p]` | the fused full-operator kernel (whole Knaus apply, one kernel instead of 111 launches) -> `full_apply_p{p}_sm90.ptx` |
| `test/dss_gpu_pipeline.py [p]` | the cell-wise DSS -> `dss_p{p}_sm90.ptx` (`--precond`: the four Jacobi variants -> `precond_p{p}_sm90.ptx`; `--bicgstab`: vector updates, partial folding and Krylov steps -> `bicgstab_p{p}_sm90.ptx`, gate `tools/emu_bicg.cpp`; `--pmg`: Chebyshev steps, masked copies, transfers, dots of the V-cycle -> `pmg_sm90.ptx`, gate `tools/emu_pmg.cpp`); `--emulate [--emu-tsan]` runs it on the CPU (`tools/emu_dss.cpp`), bit-exact against the hand kernel's formula on random tables |
| `test/bp_solver_pipeline.py` | generate or emulate FCG, the geometric stages, and the degree-specific polynomial stages described below |
| `make_ptx_warp.sh` | the warp->tensor-core bridge gate -> `warp_mma_sm90.ptx` |

For an SM90 BP3 run, pass `--pmg-ptx --fcg-ptx` to select generated
polynomial stages and FCG updates. With two pre- and post-smoothing steps,
the degree-three run uses `--pmg-two-step --pmg-fused-restrict`. This loads
`pmg_p3_sm90.ptx` and `p3_two_step_sm90.ptx`. The degree-seven run uses
`--pmg-masked-residual` with `pmg_sm90.ptx` and `pmg_residual_sm90.ptx`.
For a geometric hierarchy, set a positive `--h-levels` count and add
`--h-ptx`. The driver prints the launches from the last solve. MPI, hypre
and hierarchy construction stay outside the generated kernels.

The wing line smoother selects lookahead explicitly. Use `--smoother lines
--lines-ahead 8` for the hand-written path and add `--lines-ptx` for the
generated path. Leave out `--lines-ahead` or set it to zero to turn it off.

For the GH200 wing runs, the default degree-three node-line residual groups
four elements per block, reads faces directly and separates the edge and
corner sums. Only the two residual entries change. To reproduce the
single-warp control in a separate directory, run
`MARSIR_GENERATED=build/control python3 test/dss_gpu_pipeline.py 3 --lines --dss-warps=1`.

The wing scaling runs use `--domain --sfc-points density` with a static,
open, single-block FP64 hex mesh, GPU-aware MPI and a nonempty input
slice on every rank. At setup the GPU maps element centres by cumulative
element counts along each axis. Cornerstone still assigns the Hilbert
intervals and redistributes elements. The owner lookup uses the same map
while mesh coordinates and vertex keys stay physical. The default is still
`corner`. The controls `centre` and `line` use unscaled centres or add a
direction penalty to the density map. Partition cuts can change iteration counts.

Use the following options together with the BP3 mesh and PTX paths:

```sh
--spec bp3 --p 3 --mg --amg --h-levels 0 --domain --sfc-points density \
--smoother lines --lines-ptx --lines-ahead 8 --lines-max-block 256 \
--lines-update requested --lines-residual summed --amg-cycles 1 --amg-consolidate -1 \
--pmg-ptx --pmg-masked-residual --fcg-ptx \
--dss-ptx generated/dss_p3_sm90.ptx --amg-dss-ptx generated/dss_p1_sm90.ptx
```

The degree-three node-line residual has an optional schedule for launches over
interior elements. It uses four warps per block and reads face values directly.
A null ghost pointer selects the local gather loop. Boundary launches retain
remote-copy lookups. From this directory, run:

```sh
python3 test/dss_gpu_pipeline.py 3 --lines --dss-warps=4 --dss-direct-faces --dss-interior
```

This writes `generated/lines_p3_sm90.ptx`. Run the same command with
`--emulate` to check local and remote gathers against the CPU reference.
To regenerate the default PTX, run `python3 test/dss_gpu_pipeline.py 3 --lines`.

## Gates

**CPU execution** (`python3 test/exec_gate.py`, needs numpy): lowers mir
through the same `--convert-mir-to-linalg` the GPU path uses, executes with
`mlir-cpu-runner`, compares against NumPy *in-IR* (a second `mir.flux`
computes `|y−exp|·1e12`, immune to print precision). Six gates, all PASS:
contract==einsum, PA chain with the real CVFEM flux, `.op -> mir -> executed`,
ragged simplex (bit-exact), the **full HO operator vs a NumPy Knaus oracle**
(9.4e-16), and the **fused batched operator** at E=4 (1.8e-15).

**GPU** (`tools/`, driver-API-only harnesses: dlopen `libcuda.so.1`, `_v2`
symbols, build with `g++ -O2 <file>.cpp -ldl` on bare compute nodes):

- `run_ptx_gate.cpp` — single-warp sweep: **bit-exact on GH200**.
- `run_ptx_batched.cpp` — batched sweep + throughput
  (`<ptx> <E> [kernel] [warps/block]`; v4 kernel is `sweep_kernel`).
- `run_ptx_full.cpp` — fused full operator vs a built-in CPU Knaus oracle
  (`<ptx> <E> <p> [tpb]`).
- `run_warp_mma.cpp` — the warp->mma bridge: checks the per-lane fragment
  indexing against hardware (GH200 run pending).

## Measured (GH200)

Sweep tuning at E = 1M, all bit-exact — schedule changes only, zero dialect
changes: v1 23.9 ms (~539 GB/s, 13% of HBM peak) -> v3 elems/block packing
17.8 ms (~723 GB/s) -> **v4 accumulator hoist 4.404 ms (~2926 GB/s, ~73% of
peak)**. v5 showed no further gain (latency-bound; the toy sweep is tuned
out).

Fused full operator (scalar thread-per-element baseline): p=3 E=1M 34.8 ms
(~135 GB/s); p=7 E=131k 77.7 ms (~68 GB/s, spills). The ~30-40x gap to the
sweep ceiling is the quantified motivation for the warp/tensor-core work.

## Remaining (honest)

- GH200-run the warp->mma PTX gate (`run_warp_mma`); lowering to
  `nvvm.mma.sync {row,col,m8n8k4}` is verified, hardware is not.
- Integrate `--mir-warp-wrap` + `--mir-warp-distribute` into the full-operator
  payload; measure against the 2926 GB/s ceiling; smem-staging fallback for
  non-mma contract shapes.
- edof gather/scatter, then the head-to-head vs `mars_ho_dmma_bench`.
- Remaining simplex sweeps (q/p + transposes) and a ragged scheduling story.
- An MLIR 19 install on Alps for native iteration (PTX-only works today).
