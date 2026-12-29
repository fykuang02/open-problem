"""Exact finite FK checks with rational odds and a wired side."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict

edges=[(i,j) for i in range(6) for j in range(i+1,6)
       if abs(i%3-j%3)+abs(i//3-j//3)==1]
def base(bits):
    a=list(range(6))
    for u,v in [(2,5)]+[e for c,e in zip(bits,edges) if c]:
        i,j=a[u],a[v]
        a=[j if x==i else x for x in a]
    return 2**(len(set(a))-1)
def laws(odds):
    z=[F(0)]*3
    data=defaultdict(lambda:[F(0)]*3)
    full={}
    for bits in product([0,1],repeat=len(edges)):
        k=sum(bits)
        w=base(bits)*odds**k
        for t in range(3):
            z[t]+=w*k**t
            data[bits[:3]][t]+=w*k**t
        full[bits]=(k,w)
    m=z[1]/z[0]
    var=z[2]/z[0]-m*m
    out={}
    for g,(w,s,q) in data.items():
        prob=w/z[0]
        a=s/w-m
        b=q/w-(s/w)**2-var
        d=prob*a
        h=prob*(b+a*a)
        assert d==sum(v*(k-m) for u,(k,v) in full.items() if u[:3]==g)/z[0]
        assert h==sum(v*((k-m)**2-var) for u,(k,v) in full.items() if u[:3]==g)/z[0]
        out[g]=(prob,d,h)
    assert sum(r[1] for r in out.values())==sum(r[2] for r in out.values())==0
    assert sum(h*h/p for p,h,j in out.values())<=var
    assert sum(abs(j) for p,h,j in out.values())==2*sum(max(0,-j) for p,h,j in out.values())
    return out
for b in [F(1,3),F(1),F(7,5),F(3)]:
    p=laws(b)
    print("odds",b,"visible Fisher %.9f"%float(sum(d*d/q for q,d,h in p.values())))
print("curvature, cancellation and contraction passed")
