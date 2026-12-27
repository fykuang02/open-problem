"""Run both independent numerical enclosures and the harmonic comparisons."""
from pathlib import Path
import subprocess
import sys

if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    for script in ("verify_extension.py", "check_harmonics.py", "audit_integral.py"):
        print("==", script, "==", flush=True)
        subprocess.run([sys.executable, "-I", "-B", "-S", *(["-O"] if not __debug__ else []),
                        script], cwd=here, check=True)
