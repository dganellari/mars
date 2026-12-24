#!/usr/bin/env python3
"""Regenerate the committed kernel files and check they are byte-identical to git HEAD.

The pipelines write into generated/, so git is the reference: a change to a pass or a
pipeline that alters any committed PTX shows up as a diff. Run from marsir-mlir/ after
building build/tools/mir-opt:

  python3 test/check_generated.py                    all files in MANIFEST, against git HEAD
  python3 test/check_generated.py bp3 dss            only entries whose output starts with these
  python3 test/check_generated.py --snapshot=DIR     also copy every regenerated file to DIR
  python3 test/check_generated.py --against=DIR      compare with DIR instead of git HEAD
  python3 test/check_generated.py --frozen           also regenerate the FROZEN files (they differ)

With MARSIR_GENERATED set (the MARS CMake build does this), the pipelines write into that
directory and each file is compared with the committed copy in generated/, so the source
tree is left untouched.

--snapshot/--against guard a refactor: snapshot with the unchanged compiler, then check each
step against it.

FROZEN files are older than the compiler: later schedule commits did not regenerate them, and
the current compiler no longer reproduces them. They are kept as committed, because MARS loads
them in measured solves (hl_cellwise: the p-multigrid operators of mars_marsir_cellwise_solve
--pmg-ptx) or because a new version needs a GPU run first (hl_full_p7_nochain).
The check skips their regeneration and requires the committed bytes (SHA-256 below), so a
commit that replaces one fails until it is also removed from FROZEN: regenerate it, validate it
on the GPU and remove it in the same commit.

Files under generated/ not in MANIFEST are research artifacts of the older make_ptx_*.sh
scripts; they are listed as not covered, never silently skipped. On failure the regenerated
files are left in place for inspection; `git checkout generated/` restores them."""
import filecmp
import hashlib
import os
import shutil
import subprocess
import sys

from marsir_paths import COMMITTED, GENERATED

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)

# output file -> pipeline arguments (python3 test/<script> <args>)
MANIFEST = {}
for spec in ("bp1", "bp3", "bp1_tri", "bp3_tri"):
    for p in (1, 3, 7):
        MANIFEST[f"{spec}_p{p}_sm90.ptx"] = ["bp_gpu_pipeline.py", spec, str(p)]
MANIFEST["hl_full_p7_sm90.ptx"] = ["hl_gpu_pipeline.py", "7"]
MANIFEST["hl_full_p7_nochain_sm90.ptx"] = ["hl_gpu_pipeline.py", "7", "--no-chain"]
for p in (1, 3):
    MANIFEST[f"hl_cellwise_p{p}_sm90.ptx"] = ["hl_gpu_pipeline.py", str(p), "--cellwise"]
for p in (1, 3, 7):
    MANIFEST[f"hl_cellwise_p{p}_f32_sm90.ptx"] = ["hl_gpu_pipeline.py", str(p), "--cellwise", "--f32"]
for p in (1, 3, 7):
    MANIFEST[f"dss_p{p}_sm90.ptx"] = ["dss_gpu_pipeline.py", str(p)]
MANIFEST["precond_p7_sm90.ptx"] = ["dss_gpu_pipeline.py", "7", "--precond"]
MANIFEST["bicgstab_p7_sm90.ptx"] = ["dss_gpu_pipeline.py", "7", "--bicgstab"]
for p in (3, 7):
    MANIFEST[f"fcg_p{p}_sm90.ptx"] = ["bp_solver_pipeline.py", "fcg", str(p)]
for stage in ("h_levels", "pmg_residual", "p3_two_step", "pmg_p3"):
    MANIFEST[stage + "_sm90.ptx"] = ["bp_solver_pipeline.py", stage]
MANIFEST["pmg_sm90.ptx"] = ["dss_gpu_pipeline.py", "--pmg"]
MANIFEST["pmg_f32_sm90.ptx"] = ["dss_gpu_pipeline.py", "--pmg", "--f32"]
for p in (3, 7):
    MANIFEST[f"lines_p{p}_sm90.ptx"] = ["dss_gpu_pipeline.py", str(p), "--lines"]
for p in (1, 3, 7):
    for b in (8, 32):
        MANIFEST[f"block_dss_p{p}_b{b}_sm90.ptx"] = ["block_dss_gpu_pipeline.py", str(p), str(b)]
MANIFEST["tet_laplacian_sm90.ptx"] = ["tet_gpu_pipeline.py"]
for p in (1, 3, 4):
    MANIFEST[f"tet_dss_p{p}_sm90.ptx"] = ["dss_gpu_pipeline.py", str(p), "--tet"]
MANIFEST["tet_cellwise_p3_sm90.ptx"] = ["tet_gpu_pipeline.py", "--cellwise"]
MANIFEST["tet_helmholtz_p3_sm90.ptx"] = ["tet_gpu_pipeline.py", "--helmholtz"]
MANIFEST["tet_mass_p3_sm90.ptx"] = ["tet_gpu_pipeline.py", "--mass"]

# file -> (the commit that produced it, SHA-256 of the committed bytes)
FROZEN = {
    "hl_cellwise_p1_sm90.ptx": ("c01de5f80", "085d5fb4050441b416ac676c76332ee235cc42e2e6bff9da106fc3a7f7de4570"),
    "hl_cellwise_p3_sm90.ptx": ("c01de5f80", "5ee6fbd412f3647bc5ba156c6e2a970bd95b2c2ce689908ce6195f7be02257c1"),
    "hl_cellwise_p1_f32_sm90.ptx": ("c01de5f80", "6d7099da70a708c57c6104f4f8b21779b43ea97fc8f768fabb8d9e6789ac4a26"),
    "hl_cellwise_p3_f32_sm90.ptx": ("c01de5f80", "a47d74a7a1121d9629fc9587c5e7e91c1e228997cc114d716e8fbbfb7ccb843a"),
    "hl_cellwise_p7_f32_sm90.ptx": ("698d64110", "76c5d95bdb44b7255ec40b830fca3770b6abf6346437ca254b4b5fc75fe78e46"),
    "hl_full_p7_nochain_sm90.ptx": ("c86669f4f", "c6b7c9c63f5b889eb15595378d61807363044837c0e6cdf251dda6bc41af6007"),
}


def main():
    opt = {a.split("=", 1)[0]: a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--")}
    only = [a for a in sys.argv[1:] if not a.startswith("--")]
    snapshot, against = opt.get("--snapshot"), opt.get("--against")
    frozen = "--frozen" in sys.argv
    if snapshot:
        os.makedirs(snapshot, exist_ok=True)
    gen = GENERATED
    in_tree = os.path.realpath(GENERATED) == os.path.realpath(COMMITTED)
    uncovered = sorted(f for f in os.listdir(COMMITTED) if f not in MANIFEST)
    failed = []
    for out, args in MANIFEST.items():
        if only and not any(out.startswith(o) for o in only):
            continue
        if out in FROZEN and not frozen:
            commit, digest = FROZEN[out]
            with open(os.path.join(COMMITTED, out), "rb") as f:
                same = hashlib.sha256(f.read()).hexdigest() == digest
            if not same:
                failed.append(out)
                print(f"FAIL {out}: frozen (from {commit}) but its bytes changed")
            else:
                print(f"frozen {out} (from {commit})")
            continue
        run = subprocess.run([sys.executable, os.path.join(HERE, args[0]), *args[1:]], cwd=ROOT,
                             capture_output=True, text=True)
        missing = not os.path.exists(os.path.join(gen, out))
        if against or not in_tree:
            ref = os.path.join(against or COMMITTED, out)
            same = not missing and filecmp.cmp(os.path.join(gen, out), ref, shallow=False)
        else:
            same = subprocess.run(["git", "diff", "--quiet", "--", os.path.join("generated", out)], cwd=ROOT).returncode == 0
        if snapshot and not missing:
            shutil.copy2(os.path.join(gen, out), os.path.join(snapshot, out))
        if run.returncode != 0 or not same or missing:
            why = (f"pipeline exit {run.returncode}" if run.returncode else "missing" if missing
                   else f"differs from {against or ('HEAD' if in_tree else 'the committed copy')}")
            failed.append(out)
            print(f"FAIL {out}: {why}  (test/{' '.join(args)})")
            if run.returncode:
                print("     " + "\n     ".join((run.stderr or run.stdout).strip().splitlines()[-5:]))
        else:
            print(f"ok   {out}")
    print(f"not covered (no pipeline command): {', '.join(uncovered)}")
    print("GENERATED CHECK:", "PASS" if not failed else f"FAIL ({len(failed)})")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
