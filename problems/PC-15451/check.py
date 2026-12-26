"""Exact comparison over all exterior connectivity states of one square."""
from fractions import Fraction as F
from collections import defaultdict
from itertools import combinations,product
from math import sqrt,comb

edges=[(i,(i+1)%4) for i in range(4)]
def partitions():
    for a in product(range(4),repeat=4):
        if a[0]==0 and all(a[j]<=max(a[:j])+1 for j in range(1,4)):
            yield a
def connected(a,s,t,m):
    reach={s}
    for _ in range(4):
        for j,(x,y) in enumerate(edges):
            if (m>>j)&1 and (a[x] in reach or a[y] in reach):
                reach|={a[x],a[y]}
    return t in reach

def rows(a):
    for s,t in combinations(sorted(set(a)),2):
        fail=[0]*5
        for m in range(16):
            if not connected(a,s,t,m):
                fail[m.bit_count()]+=1
        yield tuple(fail)
def gap(q,r,f):
    # failure probability with conditionally improved erasures versus iid r
    correction=q**4*(1-q)/(1+q)*F(f[2],6)
    return correction+sum(c*(q**i*(1-q)**(4-i)-r**i*(1-r)**(4-i)) for i,c in enumerate(f))

counts=defaultdict(int)
for a in partitions():
    for f in rows(a):
        if a==(0,1,0,1):
            assert f==(1,0,0,0,0)
        else:
            counts[f]+=1
print("planar exterior partitions",len(list(partitions()))-1,"terminal pairs",sum(counts.values()))
q=F(50354,100000)
r=F(499999,10**6)
for f,c in sorted(counts.items()):
    delta=gap(q,r,f)
    print(f,"multiplicity",c,"failure margin %.10g"%float(delta))
    assert delta>0
print("bound on p %.10f"%((1+sqrt(float(q)))/2))

# Verify formula for two duplicate observations by summing all outputs.
for theta in [F(1,3),F(1,2),F(7,10)]:
    q=theta**2
    for m in [F(0),F(1,7),F(-9,10)]:
        def post(y):
            pri={s:(1+s*m)/2 for s in [-1,1]}
            joint={s:pri[s]*(1+s*theta*y[0])*(1+s*theta*y[1])/4 for s in pri}
            p=sum(joint.values())
            return (joint[1]-joint[-1])**2/p
        v=sum(post(y) for y in product([-1,1],repeat=2))-m*m
        assert 0<=v<=(1-m*m)*2*q/(1+q)
        if m==0:
            assert v==2*q/(1+q)
print("Direct repeated-channel checks passed")
