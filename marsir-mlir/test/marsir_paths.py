"""Tool and output locations shared by the pipeline and gate scripts.

The defaults are the standalone layout: Homebrew LLVM 19, mir-opt in marsir-mlir/build,
kernels written to marsir-mlir/generated (the committed files). The MARS CMake build
(MARS_BUILD_MARSIR_COMPILER) sets the environment variables so that CTest uses its own
mir-opt and writes into the build tree, never into the source tree:

  MARSIR_LLVM       LLVM/MLIR 19 install prefix (bin/mlir-opt, bin/clang, lib/)
  MARSIR_MIR_OPT    the mir-opt executable
  MARSIR_GENERATED  where the pipelines write their kernels
  MARSIR_WORK       scratch for the emulator builds
"""
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
MARS = os.path.dirname(ROOT)
COMMITTED = os.path.join(ROOT, "generated")

LLVM = os.environ.get("MARSIR_LLVM", "/opt/homebrew/opt/llvm")
MIROPT = os.environ.get("MARSIR_MIR_OPT", os.path.join(ROOT, "build", "tools", "mir-opt", "mir-opt"))
MLIROPT = os.path.join(LLVM, "bin", "mlir-opt")
GENERATED = os.environ.get("MARSIR_GENERATED", COMMITTED)
WORK = os.environ.get("MARSIR_WORK", os.path.join(ROOT, "build"))


def generated(name):
    os.makedirs(GENERATED, exist_ok=True)
    return os.path.join(GENERATED, name)
