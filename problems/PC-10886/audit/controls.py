"""Cross-link endpoint constants, check an independent logarithm and attack the signs."""
from fractions import Fraction as F
from pathlib import Path
from importlib.util import spec_from_file_location, module_from_spec
from contextlib import redirect_stdout
import sys, json, io
root=Path(__file__).resolve().parents[1]/'certificate'
if not __debug__:
    raise SystemExit("Enable assertions")

def load(name, path):
    sys.path.insert(0,str(path.parent))
    spec=spec_from_file_location(name,path)
    mod=module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod
lo=load("lowcheck",root/'lower/check.py')
hi=load("highcheck",root/'upper/check.py')
top=load("replay",root/'replay.py')

def enclose(r):
    # -log(1-z)/2 with z=1-1/r. Truncation plus a geometric tail.
    z=1-1/r
    assert 0<z<F(1,2)
    a=sum(z**n/(2*n) for n in range(1,101))
    b=a+z**101/(202*(1-z))
    assert top.bounds(r)[0] < a < b < top.bounds(r)[1]
    return a,b

def reject(name,fn):
    try:
        fn()
    except AssertionError:
        print("PASS rejected",name)
        return
    raise RuntimeError("unexpected success: "+name)

assert lo.R==F(15427,10000) and hi.POINT==F(79107,50000)
assert lo.TARGET==4685277000 and lo.RATE_DEN==10**9
assert all(type(v) is int for v in json.loads((root/'lower/costs.json').read_text()))
x=(lo.R-1)/(lo.R+1)
assert x>=F(lo.NUM,lo.DEN)
assert 1-x*lo.TARGET/lo.RATE_DEN==F(1721,25427000000)
l,h=enclose(lo.R),enclose(hi.POINT)
a,b=enclose(F(154204179,10**8)),enclose(F(3775,2386)-F(12,10**10))
assert a[1]<F("0.2167670640")<l[0]<h[1]<F("0.2293891806")<b[0]
assert F("0.0167655")<1-(h[1]-l[0])/(b[0]-a[1])<=1-(h[0]-l[1])/(b[1]-a[0])<F("0.0167656")
print("PASS constants, geometric margin, outward logarithms, relative narrowing 1.67655% to 1.67656%")
owner,rs,rad,q,shifts=hi.make(hi.POINT)
assert q==F(69557405743047146274327818123,70164788638405222951000000000)
assert 0<=rad<F(1,10**9) and F(199,10**9)/q>F(9,10**8)
hi.odds_bound()
assert hi.ODDS==F(78,1000)
saved=hi.ODDS
try:
    hi.ODDS=F(79,1000)
    reject("overstated source odds",hi.odds_bound)
finally:
    hi.ODDS=saved
corners=hi.geometry()[2]
hi.caps_and_shifts(corners,shifts)
reject("unavailable single flip",lambda:hi.caps_and_shifts(corners,[(0,105,1)]))
reject("negative multiplier",lambda:hi.caps_and_shifts(corners,[(0,1,-1)]))
log=io.StringIO()
with redirect_stdout(log):
    reject("empty shifts",lambda:hi.field_bounds(owner,rs,[]))
line=log.getvalue().splitlines()[0]
assert line.startswith('class   0,') and int(line.split()[-1])>=0
print(log.getvalue().strip())
print("PASS ordered endpoint and negative controls")
