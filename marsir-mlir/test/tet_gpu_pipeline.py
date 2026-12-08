#!/usr/bin/env python3
"""P4: the collapsed-tet operator from high-level mir to a GPU kernel, by passes
only -- no Python low-level emit.

    specs/tet_laplacian.op                  collapsed basis sweeps and authored flux -> mir
      --convert-mir-to-linalg               ragged scf nests + linalg
      one-shot-bufferize                    tensors -> memrefs
      --buffer-results-to-out-params        destination-passing (a kernel cannot
                                            return a buffer)
      --convert-linalg-to-loops             the NVVM pipeline does not take linalg
      --promote-buffers-to-stack            the intermediates (each 4x4x4 or smaller) as stack
                                            arrays: left on the heap they are device mallocs
                                            in every block, never freed, and 4096 blocks
                                            exhaust the 8 MB device heap (job 5565611)
      --mir-batch-elements                  warp-per-element (gpu.block_id x)
      --mir-gpu-wrap                        gpu.module { gpu.func ... kernel }
      --gpu-lower-to-nvvm-pipeline          PTX

Numerics for the operator are gated separately by exec_gate.py gate 8 (against
a dense modal matrix) and the four ragged stages by gate 7.

--cellwise: the schedule the hexahedral operators use for small elements instead of one
thread per element:
      --convert-mir-to-linalg=simplex-box   each simplex sweep as a masked linalg.generic
                                            over its bounding box (gates 7b and 8b), which
                                            the schedule distributes over lanes
      --mir-cellwise-schedule, --mir-fuse-phases, --mir-warp-per-element
                                            as in hl_gpu_pipeline.py --cellwise
  -> tet_cellwise_p3_sm90.ptx: kernel tet_laplacian, launch shape tet_laplacian__launch.
  --emulate [--emu-tsan]: the scheduled kernel on the CPU (tools/emu_tet.cpp) against MARS's
  hand-written host apply, optionally under ThreadSanitizer.

--mass selects the degree-three BP1 spec and its cell-wise schedule.

Run from marsir-mlir/:  python3 test/tet_gpu_pipeline.py [--cellwise [--emulate [--emu-tsan]]]
"""
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
from marsir_paths import MIROPT, MLIROPT, generated  # noqa: E402

# Which arguments of tet_laplacian carry one element's data. A/Ad/AT/AdT/B/Bd/
# C/Cd (1..8) are the PKD reference tables -- identical for every element, so
# batching them would be wrong. They share a type with the metrics, which is why
# --mir-batch-elements takes an explicit marker instead of guessing from shapes.
# This driver uses the fixed stored-metric ABI.
PER_ELEMENT = {0} | set(range(9, 18))     # u, then g00..g22; the out-param is appended


def run(cmd, data):
    p = subprocess.run(cmd, input=data, capture_output=True, text=True)
    if p.returncode != 0:
        sys.exit(f"FAILED: {' '.join(cmd)}\n{p.stderr[:2000]}")
    return p.stdout


def cellwise(src, name="tet_laplacian"):
    import hl_gpu_pipeline as hl
    ir = run([MIROPT, "-", "--convert-mir-to-linalg=simplex-box=true",
              "--one-shot-bufferize=bufferize-function-boundaries=true "
              "function-boundary-type-conversion=identity-layout-map"], src)
    ir = run([MLIROPT, "-", "--canonicalize", "--buffer-results-to-out-params=hoist-static-allocs=true"], ir)
    n_args = len(re.search(rf"func\.func @{name}\((.*?)\) \{{", ir, re.S).group(1).split(", "))
    mass = name == "tet_mass"
    per_element = {0, 5} if mass else PER_ELEMENT  # mass ABI: u, A, AT, B, C, g0
    elements = sorted(per_element | {n_args - 1})
    ir = run([MIROPT, "-", f"--mir-mark-kernel=func={name} elements={','.join(map(str, elements))} "
              "stage-in=0 stage-out=-1"], ir)
    ir = run([MIROPT, "-", "--mir-cellwise-schedule=warps=4", "--canonicalize", "--cse",
              "--mir-fuse-phases", "--canonicalize", "--cse",
              "--mir-warp-per-element=pad-scratch=1 fit-shared=true", "--canonicalize", "--cse",
              "--loop-invariant-code-motion"], ir)
    if "--emulate" in sys.argv:
        return hl.emulate(ir, 3, harness="emu_tet_mass.cpp" if mass else "emu_tet.cpp")
    return hl.finish(ir, 3, "", no_chain=True, prefix="tet_mass" if mass else "tet_cellwise")


def main():
    name = "tet_mass" if "--mass" in sys.argv else "tet_laplacian"
    compiler = os.path.join(os.path.dirname(ROOT), "marsir-compiler")
    src = run([sys.executable, os.path.join(compiler, "marsir-emit.py"),
               os.path.join(compiler, "specs", name + ".op"),
               "--backend", "mlir", "--degree", "3"], None)
    if "--cellwise" in sys.argv or name == "tet_mass":
        return cellwise(src, name)
    ir = run([MIROPT, "-", "--convert-mir-to-linalg"], src)
    ir = run([MLIROPT, "-",
              "--one-shot-bufferize=bufferize-function-boundaries "
              "function-boundary-type-conversion=identity-layout-map",
              "--buffer-results-to-out-params", "--convert-linalg-to-loops",
              "--promote-buffers-to-stack=max-alloc-size-in-bytes=4096"], ir)

    n_args = len(re.search(r"func\.func @tet_laplacian\((.*?)\) \{", ir, re.S).group(1).split(", "))
    elements = sorted(PER_ELEMENT | {n_args - 1})          # + the appended out-parameter
    ir = run([MIROPT, "-", f"--mir-mark-kernel=func=tet_laplacian elements={','.join(map(str, elements))}"], ir)

    ir = run([MIROPT, "-", "--mir-batch-elements", "--mir-gpu-wrap"], ir)
    ir = run([MLIROPT, "-", "--nvvm-attach-target=module=mir_kernels chip=sm_90 O=3", 
              "--gpu-lower-to-nvvm-pipeline=cubin-chip=sm_90 cubin-format=isa"], ir)

    out = generated("tet_laplacian_sm90.ptx")
    ptx = run([sys.executable, os.path.join(HERE, "extract_ptx.py"), out, "0"], ir)
    print(ptx.strip())

    p = open(out).read()
    checks = [
        ("kernel entry point",  p.count(".visible .entry tet_laplacian") == 1),
        ("element index (ctaid)", "ctaid.x" in p),
        ("fp64 multiply-add",   p.count("mul.rn.f64") > 0 and p.count("add.rn.f64") > 0),
        ("no tensor cores (tets do not fit m8n8k4)", p.count("mma.sync") == 0),
        ("no device malloc (intermediates on the stack)", "malloc" not in p),
    ]
    for name, good in checks:
        print(f"  {'ok  ' if good else 'FAIL'} {name}")
    ok = all(g for _, g in checks)
    print("TET GPU PIPELINE PASS" if ok else "TET GPU PIPELINE FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
