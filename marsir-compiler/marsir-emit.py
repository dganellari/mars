#!/usr/bin/env python3
"""marsir-emit: compile an operator spec to an IR dump or GPU/host source.

    python3 marsir-emit.py specs/laplacian.op --backend ir
    python3 marsir-emit.py specs/laplacian.op --backend cuda -o generated/laplacian_apply.cuh
    python3 marsir-emit.py specs/laplacian.op --backend host -o generated/laplacian_apply_host.hpp
"""

import argparse
import sys

from marsir import parse_spec_file, synthesize, dump
from marsir.backends import cuda, host_cpp, mlir_ir


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("spec", help="path to the .op operator spec")
    ap.add_argument("--backend", choices=["ir", "cuda", "host", "host-jvp", "mlir", "mlir-full", "mlir-full-batched"],
                    default="ir",
                    help="ir = text dump (default); cuda/host = primal source; "
                         "host-jvp = Jacobian-action host source (symbolic diff); "
                         "mlir = mir-dialect partial-assembly MLIR")
    ap.add_argument("-o", "--out", help="output file (default: stdout)")
    ap.add_argument("--degree", type=int, help="polynomial degree for Galerkin MLIR output")
    args = ap.parse_args(argv)

    op = parse_spec_file(args.spec)
    ea = synthesize(op)

    if args.degree is not None and (op.form != "galerkin" or args.backend != "mlir"):
        ap.error("--degree applies to Galerkin --backend mlir")
    if op.element == "tet" and args.backend != "mlir":
        ap.error("tet diffusion currently supports --backend mlir")
    if op.form == "galerkin" and args.backend == "mlir":
        default_degree = 3 if op.element == "tet" else 7
        text = mlir_ir.emit_galerkin(ea, p=default_degree if args.degree is None else args.degree)
    elif args.backend == "ir":
        text = dump(ea) + "\n"
    elif args.backend == "cuda":
        text = cuda.emit(ea)
    elif args.backend == "host-jvp":
        text = host_cpp.emit_jvp(ea)
    elif args.backend == "mlir":
        text = mlir_ir.emit(ea)
    elif args.backend == "mlir-full":
        text = mlir_ir.emit_full(ea)
    elif args.backend == "mlir-full-batched":
        text = mlir_ir.emit_full_batched(ea)
    else:
        text = host_cpp.emit(ea)

    if args.out:
        with open(args.out, "w") as f:
            f.write(text)
        print(f"wrote {args.out}", file=sys.stderr)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
