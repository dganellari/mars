#!/usr/bin/env python3
"""Run one MARSIR check for CTest: python3 test/ctest_gate.py REGEX [REGEX...] -- COMMAND...

Several checks print FAIL and still exit 0, and some print a PASS line per sub-check, so
neither the exit code nor a PASS match is enough on its own. The test passes only if the
command exits 0, its output matches every REGEX (the summary line, and for a driver the lines
that say which implementation ran) and no line reports FAIL, FAILED or a ThreadSanitizer data
race. The output is passed through for the CTest log.
"""
import re
import subprocess
import sys

BAD = re.compile(r"\bFAIL(ED)?\b|DATA RACE")


def main():
    if "--" not in sys.argv[2:] or sys.argv.index("--") + 1 >= len(sys.argv):
        sys.exit("usage: ctest_gate.py REGEX [REGEX...] -- COMMAND...")
    split = sys.argv.index("--")
    wants = sys.argv[1:split]
    run = subprocess.run(sys.argv[split + 1:], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                         universal_newlines=True)
    sys.stdout.write(run.stdout)
    bad = [line for line in run.stdout.splitlines() if BAD.search(line)]
    if run.returncode != 0:
        sys.exit(f"ctest_gate: exit code {run.returncode}")
    if bad:
        sys.exit("ctest_gate: failure reported: " + bad[0].strip())
    missing = [w for w in wants if not re.search(w, run.stdout)]
    if not wants or missing:
        sys.exit(f"ctest_gate: no line matches {missing[0] if missing else '(no REGEX given)'!r}")


if __name__ == "__main__":
    main()
