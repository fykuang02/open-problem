"""Run the three local checks in isolated Python processes."""
from pathlib import Path
import subprocess
import sys

if __name__ == "__main__":
    for name in ("verify_slab.py", "verify_chain.py", "verify_sharp.py"):
        print(f"--- {name} ---", flush=True)
        subprocess.run([sys.executable, "-I", "-B", name],
                       cwd=Path(__file__).resolve().parent, check=True)
    print("PASS: finite identities and interval tests for abstract transfers.")
