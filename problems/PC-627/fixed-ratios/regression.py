"""Run the two exact checks in both modes and challenge six selected equalities.

The altered sources are sent to isolated Python processes via stdin. On disk
the verifier sources and the reference outputs are only read.
"""
from pathlib import Path
import subprocess
import sys

BASE = Path(__file__).resolve().parent
CASES = [
    ("check", "deriv[i] == chi**2*A", "deriv[i] == 2*chi**2*A", "current response"),
    ("check", "conn[s,y & flag]", "conn[s,(y ^ b) & flag]", "plane derivative"),
    ("check", "bound = g.get((s,target),0) +", "bound = 0 +", "first-exit inequality"),
    ("check", "L = 2/p[i]", "L = 1/p[i]", "FK response"),
    ("second", "amount = sum(w*h", "amount = sum(2*w*h", "local response"),
    ("second", "plane_prime == degree*equal", "plane_prime == 2*equal", "plane"),
]


def run(args, source=None):
    return subprocess.run([sys.executable, "-I", "-B", *args],
                          cwd=BASE, input=source, capture_output=True,
                          encoding="utf-8", check=False)


def main():
    for name in ("check", "second"):
        expected = (BASE / (name + "_output.txt")).read_text(encoding="utf-8")
        for flags in ([], ["-OO"]):
            args = flags + [name + ".py"]
            test = run(args)
            if test.returncode or test.stderr or test.stdout != expected:
                raise RuntimeError(args, test.returncode, test.stdout, test.stderr)
            print("PASS output", *args)
    for name, before, after, label in CASES:
        source = (BASE / (name + ".py")).read_text(encoding="utf-8")
        if source.count(before) != 1:
            raise ValueError(before)
        test = run(["-OO", "-"], source.replace(before, after))
        last = test.stderr.strip().splitlines()[-1:] or [""]
        if not (test.returncode and last[0].startswith("ArithmeticError:") and label in last[0]):
            raise RuntimeError("wrong rejection or unexpected success", label, test.stderr)
        print("PASS rejected", name, label)


if __name__ == "__main__":
    main()
