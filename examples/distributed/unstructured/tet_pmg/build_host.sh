#!/usr/bin/env bash
set -euo pipefail
# Build the same .op and DSS operations for native CPU execution with MPI and hypre.
out=${1:?usage: build_host.sh output_executable}
src=$(cd -- "$(dirname -- "$0")" && pwd)
repo=$(cd "$src/../../../.." && pwd)
llvm=${MARSIR_LLVM:?set MARSIR_LLVM to the LLVM/MLIR 19 prefix}/bin
mir=${MARSIR_MIR_OPT:-$repo/marsir-mlir/build/tools/mir-opt/mir-opt}
hypre=${HYPRE_PREFIX:?set HYPRE_PREFIX to an MPI-enabled CPU installation}
tmp=$(mktemp -d "$(dirname "$out")/tet-objects.XXXXXXXX")
trap 'rm -rf -- "$tmp"' EXIT
export PYTHONDONTWRITEBYTECODE=1
lower=(--convert-scf-to-cf --expand-strided-metadata --lower-affine --convert-math-to-llvm --convert-arith-to-llvm
       --convert-index-to-llvm --convert-cf-to-llvm --finalize-memref-to-llvm)
python3 "$repo/marsir-compiler/marsir-emit.py" "$repo/marsir-compiler/specs/tet_laplacian.op" --backend mlir --degree 3 |
  "$mir" --convert-mir-to-linalg=simplex-box=true |
  "$llvm/mlir-opt" --one-shot-bufferize='bufferize-function-boundaries function-boundary-type-conversion=identity-layout-map' \
      --buffer-results-to-out-params --convert-linalg-to-loops --promote-buffers-to-stack=max-alloc-size-in-bytes=4096 \
      --canonicalize --cse "${lower[@]}" --convert-func-to-llvm=use-bare-ptr-memref-call-conv --reconcile-unrealized-casts |
  "$llvm/mlir-translate" --mlir-to-llvmir | "$llvm/clang" -Wno-override-module -O2 -x ir -c - -o "$tmp/fine.o"
for p in 1 3; do
    PYTHONPATH="$repo/marsir-compiler" python3 -c 'import sys; from marsir.backends.mlir_ir import emit_tet_dss; print(emit_tet_dss(int(sys.argv[1])))' "$p" |
      "$mir" --mir-lower-cellwise |
      "$llvm/mlir-opt" --llvm-request-c-wrappers "${lower[@]}" --convert-func-to-llvm --reconcile-unrealized-casts |
      "$llvm/mlir-translate" --mlir-to-llvmir | "$llvm/clang" -Wno-override-module -O2 -x ir -c - -o "$tmp/dss$p.o"
done
"${MPICXX:-mpicxx}" -std=c++20 -O2 -ffp-contract=off -I"$repo" -I"$hypre/include" "$src/solve.cpp" \
    "$tmp/fine.o" "$tmp/dss1.o" "$tmp/dss3.o" -L"$hypre/lib" -Wl,-rpath,"$hypre/lib" -lHYPRE -o "$out"
