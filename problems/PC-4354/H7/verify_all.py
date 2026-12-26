"""Run all seven checks, then compare the two dual sums coefficient by coefficient."""
import json
from pathlib import Path
import runpy
import subprocess
import sys
from fractions import Fraction

here = Path(__file__).resolve().parent


def compare():
    first = runpy.run_path(str(here / "verify_gap8.py"))
    second = runpy.run_path(str(here / "cross_gap8.py"))
    obj = json.loads((here / "gap8.json").read_text("ascii"))
    keys = ["","double","bond"]+[f"{s}{i}" for s in "nlzw" for i in range(1,14)]
    count = even = 0
    for a,b,c,d,rows in obj["boxes"]:
        lo,hi = Fraction(a,b), Fraction(c,d)
        even += int(hi <= 4)
        left = first["gram_sum"](first["conditions"](lo,hi,obj["cuts"]), rows)
        const, residual = second["functional"](obj["cuts"],rows,lo,hi)
        right = dict(zip(keys,[const]+residual,strict=True))
        if set(left)-set(keys) or any(left.get(k,0) != v for k,v in right.items()):
            raise ArithmeticError(("coefficient disagreement",lo,hi))
        if right["w13"] != 0:
            raise ArithmeticError("unexpected degree")
        count += len(right)
    print("Intervals through 4:", even, "above 4:", len(obj["boxes"])-even)
    print("PASS identical affine coefficients including constants and zeros:", count)


if __name__ == "__main__":
    for file in ("check_local.py","verify_gap8.py","cross_gap8.py",
                 "check_windows.py","check_shells.py",
                 "check_stationary.py","check_copies.py"):
        print("==",file,"==", flush=True)
        subprocess.run([sys.executable,"-I","-B","-S",str(here / file)],check=True)
    compare()
