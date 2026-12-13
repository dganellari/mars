"""Generate the optional FCG, polynomial and geometric stages for the BP3 solver."""
from pathlib import Path
import argparse
import subprocess
import sys

import dss_gpu_pipeline as pipeline
from marsir_paths import MIROPT, generated

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "marsir-compiler"))
from marsir.backends.mlir_ir import emit_fcg, emit_h_levels, emit_pmg, emit_pmg_residual, emit_p3_two_step


def main():
    emitters = {"fcg": emit_fcg, "h_levels": emit_h_levels, "pmg_p3": emit_pmg,
                "pmg_residual": emit_pmg_residual, "p3_two_step": emit_p3_two_step}
    parser = argparse.ArgumentParser()
    parser.add_argument("stage", choices=emitters)
    parser.add_argument("degree", type=int, choices=(3, 7), nargs="?", default=3)
    parser.add_argument("--emulate", action="store_true")
    parser.add_argument("--emu-tsan", action="store_true")
    args = parser.parse_args()
    fcg = args.stage == "fcg"
    ir = emit_fcg(args.degree) if fcg else emitters[args.stage]()
    lowering = "--mir-lower-cellwise"
    if args.stage in ("p3_two_step", "pmg_p3"):
        lowering += ("=dss-warps=4 dss-warps-degree=3 dss-split-stars-degree=3"
                     " dss-direct-faces=1 dss-direct-faces-degree=3")
    scheduled = pipeline.run([MIROPT, "-", lowering, "--mir-warp-per-element",
                              "--canonicalize", "--cse", "--loop-invariant-code-motion"], ir)
    if args.emulate or args.emu_tsan:
        if args.stage == "pmg_p3":
            return pipeline.emulate(scheduled, 7, False, False, pmg=True)
        return pipeline.emulate(scheduled, args.degree, False, False, harness=args.stage)
    nvvm = pipeline.run([MIROPT, "-", "--mir-lower-to-nvvm=noalias=true"], scheduled)
    name = f"fcg_p{args.degree}" if fcg else args.stage
    target = generated(name + "_sm90.ptx")
    print(pipeline.run([sys.executable, str(Path(__file__).with_name("extract_ptx.py")), target, "0"], nvvm))
    return subprocess.call([sys.executable, str(Path(__file__).with_name("ptx_convergence.py")), target])


if __name__ == "__main__":
    sys.exit(main())
