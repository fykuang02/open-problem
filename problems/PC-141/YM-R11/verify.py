"""Reproduce the finite arithmetic in this submission."""
from pathlib import Path
import subprocess
import sys

if not __debug__:
    raise SystemExit("Assertions required.")

here = Path(__file__).resolve().parent
for module in ["budget","gaussian","short"]:
    print("==", module, "==", flush=True)
    subprocess.run([sys.executable, "-I", "-B", module + ".py"], cwd=here, check=True)
print("All finite checks passed.")
