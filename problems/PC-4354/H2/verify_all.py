"""Run the finite certificates and independent checks, with no dependencies."""
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
TESTS = ("check_energy", "check_pairs", "check_overlap", "audit_overlap",
         "check_ten", "audit_ten", "check_compression", "check_cubic",
         "audit_compression", "check_two", "check_mask")


def main():
    flags = ["-E", "-S", "-B"] + ["-O"]*sys.flags.optimize
    for test in TESTS:
        print("==", test, "==", flush=True)
        subprocess.run([sys.executable, *flags, str(ROOT/(test+".py"))],
                       check=True, cwd=ROOT)
    print("All", len(TESTS), "finite checks passed.")


if __name__ == "__main__":
    main()
