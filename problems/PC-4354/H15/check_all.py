"""Replay H15 in isolated interpreters. No network access."""
import argparse
from pathlib import Path
import subprocess
import sys
import re

here = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--input", type=Path, default=here/"source.npz",
                    help="Wang's x324_C600_int.npz, defaults to ./source.npz beside this file")
parser.add_argument("--dilute",type=Path,default=here/"strip16x4_n3-4.npz",
                    help="Wang's strip16x4_n3-4.npz for the 3/4 density trial")
parser.add_argument("--quick",action="store_true",help="Skip the strip contractions, treating their bounds as inputs")
args=parser.parse_args()
flags=["-I","-B"]+([] if __debug__ else ["-O"])
if not args.quick and not (args.input.is_file() and args.dilute.is_file()):
    parser.error("Missing trial input. Run python -IB fetch_strip.py --fetch or supply --input PATH --dilute PATH.")
for program in ["verify_collective.py","audit_collective.py","verify_nambu.py","audit_nambu.py","verify_widths.py","cross_strip.py",
                "audit_strip_roundoff.py","audit_station.py","audit_polynomial.py","verify_station.py"]:
    print("==",program,"==",flush=True)
    cmd=[sys.executable,*flags,str(here/program)]
    subprocess.run(cmd,cwd=here,check=True)

if args.quick:
    print("Quick run only. All strip bounds remain assumptions.")
    sys.exit(0)

for wrap, threshold in [(False, -662600000000), (True, -667610000000)]:
    suffix=["--width4"] if wrap else []
    print("== verify_strip.py"+(" --width4" if wrap else "")+" ==",flush=True)
    cmd=[sys.executable,*flags,str(here/"verify_strip.py"),"--input",str(args.input.resolve()),*suffix]
    result=subprocess.run(cmd,cwd=here,check=True,stdout=subprocess.PIPE,text=True)
    print(result.stdout,end="",flush=True)
    caps=re.findall(r"^Upper estimate in trillionths (-?[0-9]+)$",result.stdout,re.M)
    if len(caps)!=1 or int(caps[0])>=threshold:
        raise ArithmeticError("Strip estimate must strictly beat the input to the pair proof")

print("== verify_dilute.py ==",flush=True)
subprocess.run([sys.executable,*flags,str(here/"verify_dilute.py"),"--input",str(args.dilute.resolve())],
               cwd=here,check=True)
