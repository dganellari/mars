#!/usr/bin/env python3
"""Run one MARSIR check for CTest: python3 test/ctest_gate.py REGEX -- COMMAND...

Several checks print FAIL and still exit 0, and some print a PASS line per sub-check, so
neither the exit code nor a PASS match is enough on its own. The test passes only if the
command exits 0, its output contains REGEX (the summary line) and no line reports FAIL,
FAILED or a ThreadSanitizer data race. The output is passed through for the CTest log.
"""
import re
import subprocess
import sys

BAD = re.compile(r"\bFAIL(ED)?\b|DATA RACE")


def main():
    if len(sys.argv) < 4 or sys.argv[2] != "--":
        sys.exit("usage: ctest_gate.py REGEX -- COMMAND...")
    want = re.compile(sys.argv[1])
    run = subprocess.run(sys.argv[3:], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
    sys.stdout.write(run.stdout)
    bad = [line for line in run.stdout.splitlines() if BAD.search(line)]
    if run.returncode != 0:
        sys.exit(f"ctest_gate: exit code {run.returncode}")
    if bad:
        sys.exit("ctest_gate: failure reported: " + bad[0].strip())
    if not want.search(run.stdout):
        sys.exit(f"ctest_gate: no line matches {sys.argv[1]!r}")


if __name__ == "__main__":
    main()
