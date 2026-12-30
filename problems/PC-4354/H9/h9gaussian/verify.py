"""Run local checks without rerunning optimization. See README.md for the latter."""
from h9 import np
from pathlib import Path
from subprocess import run
import sys
if __name__=="__main__":
    for name in ("check_fock.py","check_integer.py","certify.py","audit.py"):
        print(name,flush=True)
        run([sys.executable,"-B",str(Path(__file__).resolve().parent/name)],check=True)
