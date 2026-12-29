"""Replay all finite H18 checks from this directory, including the full curve."""
from pathlib import Path
import sys
import subprocess
import platform

ROOT = Path(__file__).resolve().parent
if __name__ == "__main__":
    import numpy
    import numba
    print("Python", platform.python_version(), "NumPy", numpy.__version__,
          "Numba", numba.__version__, flush=True)
    for file in ("check_density.py", "verify_h18.py", "check_pressure.py",
                 "check_fluctuation.py", "check_bcs.py", "check_dynamic.py",
                 "audit_legs.py", "check_spectrum.py", "check_exponential.py"):
        mode = "-IBO" if file == "check_spectrum.py" else "-IBSO"
        print("\n$ python", mode, file, flush=True)
        subprocess.run([sys.executable, mode, file], check=True, cwd=ROOT)
    print("PASS: nine finite checks completed. The analytic arguments need separate review.")
