"""Recompute the ordered-tree bounds from the independent GKL enumeration.

Generate counts.tsv using counts.c first. No external Python package is used.
Arguments: W, left endpoint, right endpoint as integers per 100000.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
import sys

def load_rows(width, filename="counts.tsv"):
    rows=defaultdict(int)
    widths=set()
    with open(filename,encoding="ascii") as f:
        for line in f:
            w,l,r,n,z,t=map(int,line.split())
            if w>width: break
            assert 0<=l<w and 0<=r<2*w and 1<=n<=w and 3<=z<=w+2 and t>0
            widths.add(w)
            rows[w,l,r,n,z]+=t
    assert widths==set(range(1,width+1))
    return rows

def estimate(hist,W,lo,hi,original=False):
    # Fold weights by orientation, width and required excursion length.
    assert 6<=W<=32 and 0<=lo<=hi<=F(2,7)
    Q=1-lo
    q=1-hi
    @lru_cache(None)
    def mass(n,z):
        x=min(max(lo,F(n,n+z)),hi)
        return x**n*(1-x)**z
    sides=[[[F(0)]*(2*W+1) for _ in range(W+1)] for _ in range(2)]
    for (w,l,r,n,z),t in hist.items():
        if w<=W and (l or r):
            f=t*mass(n,z)
            if r:sides[0][w][r]+=f
            if l:sides[1][w][l]+=f
    # Partial sums for every required excursion length d = g-2.
    for D in sides:
        for row in D:
            for d in range(2*W-1,0,-1):
                row[d]+=row[d+1]
    C=F(0)
    pairs=F(0)
    for d in range(1,2*W):
        g=d+2
        factor=Q**min(d-1,3)
        a,b=([(w,row[d]) for w,row in enumerate(tab) if row[d]] for tab in sides)
        C+=factor*sum(v*F(W+2+w+g,W+2) for w,v in a+b)
        pairs+=factor*sum(u*v*(i+j+g+1) for i,u in a for j,v in b if i+j+g>W)
    # Count long seeds by stopping at first width W+1 or larger.
    # Every such seed has at least 3 ones, so the maximum mass occurs at hi.
    weights=[hi*q**s for s in range(3)]
    mean=sum(i*v for i,v in enumerate(weights,1))
    reached=[F(0)]*(W+4)
    reached[1]=hi*q**3
    for w in range(1,W+1):
        for j,v in enumerate(weights,1):
            reached[w+j]+=reached[w]*v
    seeds=sum(reached[w]*(w+1+mean/q**3)/q**3 for w in range(W+1,W+4))
    K=(F(6) if original else F(23,8))*Q**3 + F(3,W+2)*(1+Q+Q**2-3*Q**3)
    T=pairs+seeds
    return (T,C,K,C+4*K*T/(1-C))

def ceil(x,q=10**7):
    return (x*q).__ceil__()

if __name__=="__main__":
    W=int(sys.argv[1])
    A=load_rows(W)
    print("W",W,"rows",len(A),"trees",sum(A.values()))
    for l,r in zip(sys.argv[2:],sys.argv[3:]):
        a,b=F(int(l),100000),F(int(r),100000)
        out=estimate(A,W,a,b)
        print(a,b,*map(ceil,out),out[1]<1 and out[3]<1)
