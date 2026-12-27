"""Rerun all finite H11 certificates and diagnostics with the standard library."""
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import sys

ROOT = Path(__file__).resolve().parent
H13_SHA256 = 'a82c8aafe172f141a2055c7f58aba2de6e5e276825a862bdf51a088328538559'


def main():
    if len(sys.argv) > 2:
        raise SystemExit("Usage: python -I -B -S verify_all.py [path/to/H13-energy-lower/Solution.lean]")
    if len(sys.argv) == 2:
        data = Path(sys.argv[1]).read_bytes()
        if len(data) != 7122195 or sha256(data).hexdigest() != H13_SHA256:
            raise ArithmeticError("H13 source differs from AUDIT.md")
        print("PASS H13 source bytes, SHA256", H13_SHA256)
    for name in ('verify.py', 'check_seam.py', 'verify_joint.py', 'verify_second.py',
                 'check_matchings.py', 'verify_weighted.py', 'verify_obstruction.py',
                 'audit_gram.py', 'audit_seam.py', 'audit_filter.py'):
        print("---", name)
        run_path(str(ROOT / name), run_name="__main__")
    print("PASS all ten finite checks. Analytic proofs and H13 remain separate inputs.")


if __name__ == "__main__":
    main()
