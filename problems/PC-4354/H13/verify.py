"""Rebuild the H13 energy certificate from one public file and gates.txt."""
import os
for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[key] = "1"
from fractions import Fraction as F
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import numpy as np

import canonical
import transfer
import base
import middle
from gates import require, load, labels
from budget import allowance

WEIGHTS = (F(3,2), F(2,3), F(2,3), F(3,2), F(2,3), F(3,2), F(3,2), F(2,3))
GOAL = F("-0.731892")


def collect(stream):
    keys = labels()
    out = {}
    for key, a in stream:
        odd = len(key)==3 and key[0] in 'tb' and key[1] in '12'
        change = -(8 if key[-1]=='0' else 1) if odd else 0
        require(a.shape==(256,256) and a.dtype==np.float64 and np.isfinite(a).all(), key)
        require(not np.any(a[keys[:,None]-keys!=change]), "charge "+key)
        if not odd:
            a = (a+a.T)*.5
        require(canonical._norm(a) < 1.000005, "matrix norm "+key)
        out[key] = a
        print("checked",key,flush=True)
    return out


def correction(U,V,edge,origin):
    rho, ext = middle.reduced(U,edge,origin)
    j1 = F(middle.value(V,rho,ext))
    j0 = F(middle.value(middle.unit,rho,ext))
    penalty = F(0)
    for c,w in zip(middle.c4.reshape((8,256,256)),WEIGHTS):
        d = (V.T @ c) @ V - c
        p = float(np.sum((d @ d.T)*rho,axis=1).sum())
        penalty += w*F(p)
    print(f"origin {origin}   J {float(j1):.14f}   J(I) {float(j0):.14f}"
          f"   penalty {float(penalty):.14f}",flush=True)
    return j1-j0+penalty


def evaluate(bare,edge,other):
    U,V = load()
    require(all(w*WEIGHTS[(i+4)%8]==1 for i,w in enumerate(WEIGHTS)), "reciprocal weights")
    e0 = F(float(bare))
    f0 = F(float(base.energy(np.stack([middle.unit]*2),edge)))
    f1 = F(float(base.energy(U,edge)))
    print(f"bare {float(e0):.14f}   F(I) {float(f0):.14f}   F {float(f1):.14f}")
    a = correction(U,V[0],edge,0)
    b = correction(U[::-1],V[1],edge | other,2)
    raw = (e0+f1-f0+a+b)/16
    err = allowance()
    print(f"first layer {float((e0+f1-f0)/16):.14f}")
    print("unrounded rational sum",raw)
    print(f"before error budget {float(raw):.14f}   allowance {err}")
    print(f"after error budget {float(raw+err):.14f}")
    require(raw+err < GOAL, "target")
    print("PASS   e(7/8) <", GOAL, "=",float(GOAL))


def main(path):
    T,R,_ = canonical.prepare(path)
    strip = transfer.Strip(T,R)
    bare = strip.bare()
    edge = collect(transfer.groups(strip))
    other = collect(transfer.legs(strip,2))
    require(len(edge)==16 and len(other)==8,"strip matrix count")
    evaluate(bare,edge,other)


if __name__=="__main__":
    main(sys.argv[1] if len(sys.argv)>1 else "w4_m2000.npz")
