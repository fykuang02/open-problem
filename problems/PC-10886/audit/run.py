"""Offline checks. Run with python -B audit/run.py in the reviewed bundle."""
import sys, os, subprocess, hashlib, json
from pathlib import Path
from time import monotonic

if sys.flags.optimize:
    raise SystemExit("Enable assertions")
base=Path(__file__).resolve().parents[1]
env=dict(os.environ,NUMBA_BOUNDSCHECK="1",PYTHONUTF8="1")
manifest=base/'audit/hashes.json'
for name,h in json.loads(manifest.read_text()).items():
    if hashlib.sha256((base/name).read_bytes()).hexdigest()!=h:
        raise SystemExit("Modified file: "+name)
print("PASS SHA-256 manifest", flush=True)
t0=monotonic()
for name in ('certificate/replay.py','audit/controls.py','audit/disordered/count.py',
             'audit/disordered/walk.py','audit/disordered/contract.py','audit/all_arcs.py',
             'audit/green/walk_check.py','audit/ordered/compare.py','audit/ordered/audit.py'):
    print("Running",name,flush=True)
    path=base/name
    subprocess.run([sys.executable,"-B","-u",path.name],cwd=path.parent,env=env,check=True)
    print("Elapsed seconds",round(monotonic()-t0,1),flush=True)
print("PASS numerical replay and supplemental checks")
