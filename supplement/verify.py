"""Run the complete computational supplement from any working directory."""
from pathlib import Path
from subprocess import PIPE, run
import os
import sys
import tempfile
sys.dont_write_bytecode = True
import check_comparison
import check

HERE = Path(__file__).resolve().parent
PYTHON = [sys.executable, "-B"]

def compare(command, log):
    output = run(command, cwd=HERE, check=True, stdout=PIPE, text=True).stdout
    if output != (HERE / log).read_text(encoding="utf-8"):
        raise SystemExit("Output differs from " + log)
    print("PASS", log, flush=True)
    return output

def main():
    compare(PYTHON + ["check.py"], "expected-check.txt")
    check_comparison.main()
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / ("audit.exe" if os.name == "nt" else "audit")
        run([os.environ.get("CXX", "g++"), "-std=c++17", "-O3", "-Wall", "-Wextra",
             "-pedantic", "audit.cpp", "-o", str(exe)], cwd=HERE, check=True)
        out = compare([str(exe)], "expected-audit.txt")
    observed = [tuple(map(int, x.split()[1].split(',')))
                for x in out.splitlines() if x.startswith("Retained ")]
    target = set().union(*(check.orbit(t) for t in check.FIRST | {check.A,check.B,check.C,check.D}))
    if len(observed) != 45 or len(target) != 45 or set(observed) != target:
        raise SystemExit("Surviving triple lists differ")
    print("PASS all 45 surviving triples agree by name", flush=True)
    run(PYTHON + ["stability/replay.py"], cwd=HERE, check=True)
    print("PASS the complete computational supplement", flush=True)

if __name__ == "__main__":
    main()
