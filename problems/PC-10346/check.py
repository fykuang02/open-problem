"""Exhaustive small trees and all target patterns on an interval."""
from itertools import product

def costs(bits,root=True):
    if len(bits)==1:
        return []
    m=len(bits)//2
    l,r=bits[:m],bits[m:]
    out=[]
    if root or (any(l) and any(r)):
        out.append(len(bits).bit_length()-1)
    if any(l):
        out+=costs(l,False)
    if any(r):
        out+=costs(r,False)
    return out

for B in [1,2,4,8,16]:
    total=0
    for bits in product((0,1),repeat=B):
        k=sum(bits)
        if k==0:
            continue
        nodes=costs(bits)
        assert len(nodes)<=k
        assert 2**sum(nodes)*k**k <= (8*B)**k
        total+=1
    print("tiles",B,"selections",total)

for L in range(1,13):
    for target in product((0,1),repeat=L):
        active=[1]*L
        used=0
        for i,v in enumerate(target):
            if not v:
                for j in range(i,-1,-1):
                    assert active[j]>0
                    active[j]-=1
                    if j:
                        active[j-1]+=1
                    used+=1
        assert tuple(active)==target
        used+=sum(active)
        assert used<=L*L+L
print("positive-support constructions",sum(2**i for i in range(1,13)))
