"""Exact checks in d=2 on a torus of side 3, through five bonds."""
from collections import Counter
from itertools import combinations
from fractions import Fraction as F

r=3
o=(0,0)
delta=[(1,0),(0,1),(-1,0),(0,-1)]
def shift(x,d):
    return (x[0]+d[0],x[1]+d[1])
def mod(x):
    return tuple(y%r for y in x)
def link(x,y):
    return tuple(sorted((x,y)))

def expand(trees,periodic):
    new={}
    for e,v in trees.items():
        for x in v:
            for d in delta:
                y=shift(x,d)
                if periodic:y=mod(y)
                if y not in v:
                    new[e|{link(x,y)}]=v|{y}
    return new

def pairs(v):
    return {tuple(sorted((x,y))) for x,y in combinations(v,2) if mod(x)==mod(y)}

plain={frozenset():{o}}
torus=plain
outputs=Counter()
z=F(1,4)
for m in range(6):
    injective=marks=at_root=0
    for e,v in plain.items():
        ps=pairs(v)
        injective += not ps
        marks+=len(ps)
        at_root+=sum(o in p for p in ps)
        succ=0
        for p in ps:
            e2=e
            for x in p:
                y=shift(x,(1,0))
                if y not in v:e2=e2|{link(x,y)}
            succ+=e==e2
            outputs[e2,p]+=(m+1)*z**m
        assert succ<=len(ps)-bool(ps)
    assert injective==len(torus)
    assert 2*marks==(m+1)*at_root
    print(m,len(plain),injective,marks)
    plain=expand(plain,False)
    torus=expand(torus,True)
for (e,p),total in outputs.items():
    v=set(x for edge in e for x in edge)
    assert p in pairs(v)
    assert tuple(shift(x,(1,0)) for x in p) in pairs(v)
    assert total<=(1+1/z)**2*(len(e)+1)*z**len(e)
assert outputs
print("successor links checked",len(outputs))
