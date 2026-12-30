"""Run the four local checks under isolation and optimization; compare transcripts."""
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
TASKS = ("bubble", "directions", "rotation", "transfer")

def run():
    for name in TASKS:
        reference = (HERE / f"{name}_results.txt").read_text(encoding="utf-8").splitlines()
        for mode in ((),("-OO",)):
            result = subprocess.run(
                [sys.executable, "-I", "-B", *mode, str(HERE / f"check_{name}.py")],
                cwd=HERE, text=True, encoding="utf-8", capture_output=True,
            )
            if result.returncode or result.stdout.splitlines()!=reference or result.stderr:
                raise SystemExit(f"{name}, options {mode}: {result.returncode}\n"
                                 f"stdout:\n{result.stdout}\nstderr:\n{result.stderr}")
        print(f"PASS {name} (isolated and optimized)")
    print("Finite checks only. Analytic arguments and external inputs require review.")

if __name__=="__main__":
    run()
