"""Run the finite checks with an isolated Python 3.10+ interpreter."""
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
for script in ("check_endpoint.py", "check_kernel.py", "check_pressure.py"):
    print("==", script, "==", flush=True)
    subprocess.run([sys.executable, "-I", "-B", "-S", script], cwd=ROOT, check=True)
print("PASS all finite H17 checks. Thermodynamic claims require the proofs.")
