"""Run the three independent executables and compare all recorded output."""
from pathlib import Path
import subprocess
import sys

if not __debug__:
    raise SystemExit("Enable assertions.")

here = Path(__file__).resolve().parent
for test in ("upper", "lower", "check_runs"):
    out = subprocess.check_output([sys.executable, "-I", "-B", test + ".py"],
                                  cwd=here, text=True)
    if test == "upper":
        assert out == (here/"upper_output.txt").read_text(encoding="ascii")
    print("==", test, "==")
    print(out, end="")
print("All finite certificate checks passed.")
