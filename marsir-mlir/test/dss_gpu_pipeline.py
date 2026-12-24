#!/usr/bin/env python3
"""The cell-wise DSS from HIGH-LEVEL mir to a GPU kernel, by passes only.

    mlir_ir.emit_dss                one mir.dss op on the topology tables
      --mir-lower-cellwise              per-element parallel phases (own copies, face
                                    pairs, edge/corner stars, write-back); the
                                    reference-hex tables become constant globals
      --mir-warp-per-element        elements -> blocks (grid-stride), phases ->
                                    lane-cyclic loops, a barrier between phases,
                                    scratch -> shared
      --mir-gpu-wrap                gpu.func kernel (the tables move along)
      explicit NVVM lowering        as in hl_gpu_pipeline.py
      --mir-noalias-descriptors     the arguments' data pointers noalias, so
                                    read-only buffers load as ld.global.nc
      -> PTX

Kernel contract: dss_p{p}(values, ghost, elements, face_nbr, face_code, edge_of,
edge_off, edge_ent, vert_of, vert_off, vert_ent, out), every argument a 1-D
memref descriptor; block = 32, any grid (grid-stride over the listed elements).
Measured on GH200 at 64^3 (mars_cellwise_unstructured_dss --dss-ptx): bit-identical
to the hand kernel, 1.25-1.27 ms plain / 1.36-1.37 ms rotated against its
1.05 / 1.19 ms. Tried and measured slower: tables in shared memory (2.2-3.3 ms),
fewer blocks striding over the elements (1.47 ms), descriptors prefetched in the
staging phase (1.31 ms).

--emulate: the same kernel body with --mir-emulate-warp instead of
--mir-gpu-wrap, run on the CPU by tools/emu_dss.cpp (32 threads per element) and
compared bit for bit with the hand kernel's formula; --emu-tsan adds
ThreadSanitizer, which reports any shared access no barrier orders.

--precond: the Jacobi preconditioner instead, in the four variants the Krylov
solvers call (no dots, <a, z>, <z, z>, both; mlir_ir.emit_dss_precond_all: mir.dss
with an epilogue), one module, precond_p{p}_sm90.ptx. The CPU gate checks the
variant with both dots.

--bicgstab: the other BiCGStab kernels (vector updates as mir.cellwise; partial
folding, finish and step kernels as structured parallel loops; mlir_ir.emit_bicgstab),
bicgstab_p{p}_sm90.ptx, CPU gate tools/emu_bicg.cpp. Mapped before canonicalizing:
the one-iteration element loop of a finish kernel would otherwise fold away.

--pmg: the per-iteration kernels of the p-multigrid V-cycle 7 -> 3 -> 1 besides the
operators (Chebyshev steps, masked residual copies, transfers as mir.interpolate,
dot products; mlir_ir.emit_pmg), pmg_sm90.ptx, CPU gate tools/emu_pmg.cpp. The
operators at p = 3 and 1 come from hl_gpu_pipeline.py (p = 3 with --no-chain).

--lines: the per-iteration kernels of the node-line smoother at degree p (NodeLines of
mars_cellwise_lines.hpp; mlir_ir.emit_lines): residual DSS (of b or b - y), the Chebyshev
update as mir.dss with an epilogue (first0 / first / next), and the banded block solves as
structured loops, one lane per block; lines_p{p}_sm90.ptx, CPU gate tools/emu_lines.cpp.

Run from marsir-mlir/:  python3 test/dss_gpu_pipeline.py [p] [--precond | --bicgstab | --pmg | --lines | --tet] [--emulate [--emu-tsan]]
                        [--dss-warps=N [--dss-warps-degree=P]] [--dss-hoist=0|1] [--dss-direct-faces]
                        (override the DSS lowering; --dss-warps-degree limits --dss-warps to degree P)
"""
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
MARS = os.path.dirname(ROOT)
from marsir_paths import LLVM, MIROPT, MLIROPT, WORK, generated  # noqa: E402


def run(cmd, data):
    p = subprocess.run(cmd, input=data, capture_output=True, text=True)
    if p.returncode != 0:
        sys.exit(f"FAILED: {' '.join(cmd[:3])} ...\n{p.stderr[:2000]}")
    return p.stdout


def main():
    argv = [a for a in sys.argv[1:] if not a.startswith("--")]
    p = int(argv[0]) if argv else 7
    precond = "--precond" in sys.argv
    bicg = "--bicgstab" in sys.argv
    pmg = "--pmg" in sys.argv
    lines = "--lines" in sys.argv
    tet = "--tet" in sys.argv
    if tet and (precond or bicg or pmg or lines or "--f32" in sys.argv):
        raise ValueError("--tet generates the standalone FP64 nodal DSS")
    real = "f32" if "--f32" in sys.argv else "f64"   # --pmg --f32: the single-precision V-cycle kernels
    emitter = "emit_pmg" if pmg else "emit_lines" if lines else "emit_bicgstab" if bicg else (
        "emit_dss_precond_all" if precond else "emit_tet_dss" if tet else "emit_dss")
    src = run([sys.executable, "-c", f"""
import sys; sys.path.insert(0, {os.path.join(MARS, 'marsir-compiler')!r})
from marsir.backends import mlir_ir
sys.stdout.write(mlir_ir.{emitter}({repr(real) if pmg else p}))
"""], "")
    early_cleanup = [] if bicg or pmg or lines or tet else ["--canonicalize", "--cse"]
    # The standalone DSS kernel's shape by degree, from GH200 BP1 timings against the hand
    # kernel: two elements per block at p = 3, descriptors once per element at p = 7.
    # Explicit schedule options still select the original experiments.
    plain = emitter == "emit_dss"
    warps = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--dss-warps=")), "2" if plain and p == 3 else None)
    hoist = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--dss-hoist=")), "1" if plain and p == 7 else None)
    shape = [f"dss-warps={warps}"] * (warps is not None) + \
            [f"dss-hoist-entities={'true' if hoist == '1' else 'false'}"] * (hoist is not None)
    degree = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--dss-warps-degree=")), None)
    if degree is not None:
        shape.append(f"dss-warps-degree={degree}")
    if "--dss-interior" in sys.argv:
        if not lines:
            raise ValueError("interior residual experiment requires --lines")
        shape.append("dss-interior=true")
    if "--dss-direct-faces" in sys.argv:
        shape.append("dss-direct-faces=true")
    # Group four independent element residuals per block on GH200. Keep the
    # one-warp control available via --dss-warps=1 and leave the line solve alone.
    grouped = emitter == "emit_lines" and p == 3 and not shape
    if grouped:
        shape = ["dss-warps=4", "dss-direct-faces=true", "dss-split-stars-degree=3"]
    ir = run([MIROPT, "-", "--mir-lower-cellwise" + ("=" + " ".join(shape) if shape else ""), *early_cleanup,
              "--mir-warp-per-element", "--canonicalize", "--cse",
              "--loop-invariant-code-motion"], src)
    if "--emulate" in sys.argv:
        return emulate(ir, p, precond, bicg, pmg, lines, tet)

    ir = run([MIROPT, "-", "--mir-lower-to-nvvm=noalias=true"], ir)

    name = ("pmg_f32" if real == "f32" else "pmg") if pmg else f"lines_p{p}" if lines else f"bicgstab_p{p}" if bicg else (
        f"precond_p{p}" if precond else f"tet_dss_p{p}" if tet else f"dss_p{p}")
    out = generated(f"{name}_sm90.ptx")
    print(run([sys.executable, os.path.join(HERE, "extract_ptx.py"), out, "0"], ir).strip())
    ptx = open(out).read()
    checks = [
        ("kernel entries", ptx.count(".visible .entry") == ((23 if real == "f32" else 20) if pmg else 9 if lines
                                                             else 18 if bicg else 4 if precond else 2 if tet else 1)),
        ("element index (ctaid.x)", "ctaid.x" in ptx),
        ("lane index (tid.x)", "tid.x" in ptx),
        ("no local memory", ptx.count(".local") == 0),
        ("values on the read-only path", "ld.global.nc.f64" in ptx),
        (("independent tet rows", all(op not in ptx for op in (".shared", "bar.sync", "barrier.sync", "atom.")))
         if tet else ("phase barriers", bicg or pmg or lines or ptx.count("bar.sync") + ptx.count("barrier.sync") >= (4 if p > 1 else 3))),
        ("warp collectives convergent", subprocess.run(
            [sys.executable, os.path.join(HERE, "ptx_convergence.py"), out],
            capture_output=True).returncode == 0),
    ]
    if grouped:
        for kernel in ("lines_residual0_p3", "lines_residual_p3"):
            launch = re.search(kernel + r"__launch\[16\] = \{(.*?)\}", ptx)
            checks.append((kernel + " four elements per block",
                           launch is not None and list(map(int, launch[1].split(", "))) == [128] + [0] * 7 + [4]))
    for name, good in checks:
        print(f"  {'ok  ' if good else 'FAIL'} {name}")
    shared = sum(int(x) for x in re.findall(r"\.shared \.align \d+ \.b8 \S+\[(\d+)\]", ptx))
    print(f"  shared memory {shared} B/block")
    ok = all(g for _, g in checks)
    print("HIGH-LEVEL mir.dss -> PTX: PASS" if ok else "FAILED")
    return 0 if ok else 1


def emulate(ir, p, precond, bicg, pmg=False, lines=False, tet=False, harness=None):
    ir = run([MIROPT, "-", "--mir-emulate-warp"], ir)
    work = os.path.join(WORK, "emu_dss")
    os.makedirs(work, exist_ok=True)
    tsan = "--emu-tsan" in sys.argv
    ir = run([MLIROPT, "-",
              "--convert-linalg-to-loops",   # the emulator's NaN fill of the scratch
              "--convert-scf-to-cf",
              "--expand-strided-metadata",
              "--lower-affine",
              "--convert-math-to-llvm",
              "--convert-arith-to-llvm", "--convert-index-to-llvm",
              "--convert-cf-to-llvm",
              "--finalize-memref-to-llvm",
              "--convert-func-to-llvm",
              "--reconcile-unrealized-casts"]
             + (["--ensure-debug-info-scope-on-llvm-func"] if tsan else []), ir)
    ll = run([os.path.join(LLVM, "bin", "mlir-translate"), "--mlir-to-llvmir"], ir)
    if tsan:   # TSan instruments only functions marked sanitize_thread
        ll = re.sub(r"^(define .*\))( #\d+)? \{$", r"\1 sanitize_thread\2 {", ll, flags=re.M)
    with open(os.path.join(work, "kernel.ll"), "w") as f:
        f.write(ll)
    san = ["-fsanitize=thread", "-g", "-O1"] if tsan else ["-O2"]
    cc = "/usr/bin/clang" if tsan else os.path.join(LLVM, "bin", "clang")
    run([cc, *san, "-c", os.path.join(work, "kernel.ll"),
         "-o", os.path.join(work, "kernel.o")], "")
    f32 = pmg and "--f32" in sys.argv
    exe = os.path.join(work, f"emu_{'pmg' if pmg else 'lines' if lines else 'bicg' if bicg else 'precond' if precond else 'tet_dss' if tet else 'dss'}_p{p}"
                       + ("_f32" if f32 else ""))
    source = (f"emu_{harness}.cpp" if harness else "emu_pmg.cpp" if pmg else "emu_lines.cpp" if lines else
              "emu_bicg.cpp" if bicg else "emu_tet_dss.cpp" if tet else "emu_dss.cpp")
    if harness:
        exe = os.path.join(work, f"emu_{harness}_p{p}")
    run(["/usr/bin/clang++", "-std=c++20", "-ffp-contract=off", *san, f"-DMIR_DSS_P={p}"]
        + (["-DMIR_DSS_PRECOND"] if precond else [])
        + (["-DMIR_EMU_F32"] if f32 else [])
        + (["-DMIR_EMU_TSAN"] if tsan else []) +
        ["-I", MARS, os.path.join(ROOT, "tools", source),
         os.path.join(work, "kernel.o"), "-o", exe], "")
    env = dict(os.environ, TSAN_OPTIONS="halt_on_error=1 exitcode=66")
    r = subprocess.run([exe], capture_output=True, text=True, env=env)
    if tsan and "ThreadSanitizer: data race" in r.stderr:
        print("\n".join(r.stderr.splitlines()[:24]))
        print("WARP EMULATION (TSan): DATA RACE -- a shared access no gpu.barrier orders")
        return 1
    print(r.stdout.strip() or r.stderr.strip())
    return r.returncode


if __name__ == "__main__":
    sys.exit(main())
