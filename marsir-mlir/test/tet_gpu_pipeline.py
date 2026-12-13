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

--helmholtz: y = K u + M u (emit_tet_helmholtz) on Nektar++'s collapsed quadrature, 5 x 4 x 4 points at
  p = 3, through the same --cellwise path -> tet_helmholtz_p3_sm90.ptx; per point it reads six
  symmetric metric components and the mass weight. --emulate checks it against
  applyHoHelmholtzTetElement.

--mass selects the degree-three BP1 spec and its cell-wise schedule.

Run from marsir-mlir/:  python3 test/tet_gpu_pipeline.py [--cellwise | --helmholtz | --mass] [--emulate [--emu-tsan]]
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


# The Helmholtz kernel's per-element arguments: u, the six symmetric metric components and the mass
# weight (A/Ad/AT/AdT/B/Bd/C/Cd, 1..8, are the shared tables); the out-parameter is appended.
PER_ELEMENT_HELMHOLTZ = {0} | set(range(9, 16))


def emit_tet_helmholtz(D, na, nb, nc):
    """y = K u + M u on the collapsed tet in high-level mir: degree D, na/nb/nc quadrature points
    along a/b/c (Nektar++'s rule at D = 3: 5, 4, 4). Per point the kernel reads the six symmetric
    metric components g00..g22 (G_c times the weight) and the mass weight wm (lambda times the weight
    times |det B|). The value and the gradient components share their C and B sweeps, and components
    that end in the same table are summed before their last sweep."""
    W = D + 1
    T3 = f"tensor<{W}x{W}x{W}xf64>"
    TQ = f"tensor<{na}x{nb}x{nc}xf64>"
    TF1 = f"tensor<{W}x{W}x{nc}xf64>"       # after the r sweep: (p, q, k)
    TF2 = f"tensor<{W}x{nb}x{nc}xf64>"      # after the q sweep: (p, j, k)
    TA, TAT = f"tensor<{W}x{na}xf64>", f"tensor<{na}x{W}xf64>"
    TB, TC = f"tensor<{W}x{W}x{nb}xf64>", f"tensor<{W}x{W}x{W}x{nc}xf64>"

    def sc(x, tab, axis, tin, tout, tr=False):
        attrs = f"degree = {D} : i64, axis = {axis} : i64" + (", transposed = true" if tr else "")
        return f"mir.simplex_contract {x}, {tab} {{{attrs}}} : ({tin}, {TC if axis == 2 else TB}) -> {tout}"

    def ct(x, m, tin, tm, tout):
        return f"mir.contract {x}, {m} {{axis = 0 : i64}} : ({tin}, {tm}) -> {tout}"

    def add(a, b, ty):
        return (f"mir.flux ins({a}, {b}) : ({ty}, {ty}) -> {ty} {{\n"
                "  ^bb0(%x: f64, %z: f64):\n    %s = arith.addf %x, %z : f64\n    mir.yield %s : f64\n  }")

    fields = ["g00", "g01", "g02", "g11", "g12", "g22", "wm"]
    args = (f"%u: {T3}, %A: {TA}, %Ad: {TA}, %AT: {TAT}, %AdT: {TAT}, %B: {TB}, %Bd: {TB}, %C: {TC}, %Cd: {TC}, "
            + ", ".join(f"%{x}: {TQ}" for x in fields))
    lines = [
        f"%f1 = {sc('%u', '%C', 2, T3, TF1)}",
        f"%f1d = {sc('%u', '%Cd', 2, T3, TF1)}",
        f"%f2 = {sc('%f1', '%B', 1, TF1, TF2)}",
        f"%f2b = {sc('%f1', '%Bd', 1, TF1, TF2)}",
        f"%f2c = {sc('%f1d', '%B', 1, TF1, TF2)}",
        f"%uq = {ct('%f2', '%AT', TF2, TAT, TQ)}",
        f"%gr0 = {ct('%f2', '%AdT', TF2, TAT, TQ)}",
        f"%gr1 = {ct('%f2b', '%AT', TF2, TAT, TQ)}",
        f"%gr2 = {ct('%f2c', '%AT', TF2, TAT, TQ)}",
        f"%fx:4 = mir.flux ins(%gr0, %gr1, %gr2, %uq, %g00, %g01, %g02, %g11, %g12, %g22, %wm)\n"
        f"       : ({', '.join([TQ] * 11)}) -> ({', '.join([TQ] * 4)}) {{\n"
        "  ^bb0(%d0: f64, %d1: f64, %d2: f64, %v: f64, %m00: f64, %m01: f64, %m02: f64, %m11: f64, %m12: f64,"
        " %m22: f64, %w: f64):\n"
        "    %a0 = arith.mulf %m00, %d0 : f64\n    %a1 = arith.mulf %m01, %d1 : f64\n"
        "    %a2 = arith.mulf %m02, %d2 : f64\n    %s0 = arith.addf %a0, %a1 : f64\n    %x0 = arith.addf %s0, %a2 : f64\n"
        "    %b0 = arith.mulf %m01, %d0 : f64\n    %b1 = arith.mulf %m11, %d1 : f64\n"
        "    %b2 = arith.mulf %m12, %d2 : f64\n    %t0 = arith.addf %b0, %b1 : f64\n    %x1 = arith.addf %t0, %b2 : f64\n"
        "    %c0 = arith.mulf %m02, %d0 : f64\n    %c1 = arith.mulf %m12, %d1 : f64\n"
        "    %c2 = arith.mulf %m22, %d2 : f64\n    %r0 = arith.addf %c0, %c1 : f64\n    %x2 = arith.addf %r0, %c2 : f64\n"
        "    %xm = arith.mulf %w, %v : f64\n    mir.yield %x0, %x1, %x2, %xm : f64, f64, f64, f64\n  }",
        f"%hp0 = {ct('%fx#0', '%Ad', TQ, TA, TF2)}",
        f"%hpm = {ct('%fx#3', '%A', TQ, TA, TF2)}",
        f"%hp1 = {ct('%fx#1', '%A', TQ, TA, TF2)}",
        f"%hp2 = {ct('%fx#2', '%A', TQ, TA, TF2)}",
        f"%hp0m = {add('%hp0', '%hpm', TF2)}",
        f"%hq0m = {sc('%hp0m', '%B', 1, TF2, TF1, True)}",
        f"%hq1 = {sc('%hp1', '%Bd', 1, TF2, TF1, True)}",
        f"%hq2 = {sc('%hp2', '%B', 1, TF2, TF1, True)}",
        f"%hq01 = {add('%hq0m', '%hq1', TF1)}",
        f"%yc = {sc('%hq01', '%C', 2, TF1, T3, True)}",
        f"%ycd = {sc('%hq2', '%Cd', 2, TF1, T3, True)}",
        f"%y = {add('%yc', '%ycd', T3)}",
    ]
    body = "\n".join("  " + line for line in lines)
    return f"func.func @tet_helmholtz({args}) -> {T3} {{\n{body}\n  return %y : {T3}\n}}\n"


def cellwise(src, kernel):
    import hl_gpu_pipeline as hl
    per_element = {"tet_helmholtz": PER_ELEMENT_HELMHOLTZ,
                   "tet_laplacian": PER_ELEMENT, "tet_mass": {0, 5}}[kernel]
    ir = run([MIROPT, "-", "--convert-mir-to-linalg=simplex-box=true",
              "--one-shot-bufferize=bufferize-function-boundaries=true "
              "function-boundary-type-conversion=identity-layout-map"], src)
    ir = run([MLIROPT, "-", "--canonicalize", "--buffer-results-to-out-params=hoist-static-allocs=true"], ir)
    n_args = len(re.search(r"func\.func @%s\((.*?)\) \{" % kernel, ir, re.S).group(1).split(", "))
    elements = sorted(per_element | {n_args - 1})
    ir = run([MIROPT, "-", f"--mir-mark-kernel=func={kernel} elements={','.join(map(str, elements))} "
              "stage-in=0 stage-out=-1"], ir)
    ir = run([MIROPT, "-", "--mir-cellwise-schedule=warps=4", "--canonicalize", "--cse",
              "--mir-fuse-phases", "--canonicalize", "--cse",
              "--mir-warp-per-element=pad-scratch=1 fit-shared=true", "--canonicalize", "--cse",
              "--loop-invariant-code-motion"], ir)
    if "--emulate" in sys.argv:
        harness = "emu_tet_mass.cpp" if kernel == "tet_mass" else "emu_tet.cpp"
        return hl.emulate(ir, 3, harness=harness, defines=["-DTET_HELMHOLTZ"] if kernel == "tet_helmholtz" else [])
    prefix = "tet_cellwise" if kernel == "tet_laplacian" else kernel
    return hl.finish(ir, 3, "", no_chain=True, prefix=prefix)


def main():
    if "--helmholtz" in sys.argv:
        if "--mass" in sys.argv:
            sys.exit("Choose either --helmholtz or --mass")
        return cellwise(emit_tet_helmholtz(3, 5, 4, 4), "tet_helmholtz")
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
