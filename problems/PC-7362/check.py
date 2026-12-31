"""Exact mass check for the adaptive common-cluster exploration."""
from itertools import product
from fractions import Fraction as F
from collections import defaultdict

edges=[(0,1),(1,2),(2,3),(3,0),(1,3)]
def law(w):
    raw={}
    for bits in product([0,1],repeat=len(edges)):
        lab=list(range(4)); mass=1
        for bit,(i,j),v in zip(bits,edges,w):
            if bit:
                mass*=v
                lab=[lab[i] if x==lab[j] else x for x in lab]
        if mass: raw[bits]=mass*4**len(set(lab))
    return {a:F(v,sum(raw.values())) for a,v in raw.items()}
laws=[law((k,3,4,2,1)) for k in (4,1,0)]
found=[defaultdict(F) for _ in laws]
def prob(L,H,i):
    obs=[(x,p) for x,p in L.items() if all(x[j]==z for j,z in H.items())]
    return sum(p*x[i] for x,p in obs)/sum(p for x,p in obs)
def rec(S,hist,mass):
    todo=[i for i in range(len(edges)) if i not in hist[0]]
    if not todo:
        for out,H in zip(found,hist):out[tuple(H[i] for i in range(len(edges)))]+=mass
        return
    front=[i for i in todo if S.intersection(edges[i])]
    i=front[0] if front else todo[0]
    ps=[prob(L,H,i) for L,H in zip(laws,hist)]
    assert ps[0]==max(ps)
    if not front: assert len(set(ps))==1
    knots=sorted({F(0),F(1),*ps})
    for lo,hi in zip(knots,knots[1:]):
        HH=[{**H,i:int(lo<p)} for H,p in zip(hist,ps)]
        rec(S.union(edges[i]) if front and HH[0][i] else S,HH,mass*(hi-lo))
rec({0,1},[{} for _ in laws],F(1))
assert found==laws
print('All three FK marginals exactly recovered:',[len(L) for L in laws])
