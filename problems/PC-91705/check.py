"""Enumerate capped trees, check taper gradients and pivotal deletions."""
from itertools import product
from math import comb
from random import Random


def trial(L, D, live):
    # Binary heaps 1..2^(L+1)-1 on either side.
    sides = []
    for i in range(2):
        A = {1}
        for x in range(2, 1 << (L+1)):
            if x//2 in A and (i,x) in D:
                A.add(x)
        sides.append(A)
    H = [max(A).bit_length()-1 for A in sides]
    u = {}
    if live:
        t = int(H[0]>H[1])
        A = sides[t]
        marked = {x for x in A if x >= 2**L}
        for x in sorted(A,reverse=True):
            if x in marked and x>1:
                marked.add(x//2)
        ell = L//2
        for x in sorted(A):
            dec = int(x in marked and 1 < x < 2**(ell+1))
            u[t,x] = (u[t,x//2] if x>1 else ell)-dec
        assert u.get((0,1),0)+u.get((1,1),0)==ell
        assert not any(u[t,x] for x in A if x>=2**L)
        cost = sum((u[t,x]-u[t,x//2])**2 for x in A if x>1)
        assert cost == sum(1 for x in marked if 1 < x < 2**(ell+1))
        assert cost == 0 or H==[L,L]
    return H,u


def test(L,D):
    H,u = trial(L,D,True)
    changes = {}
    for f in D | {None}:
        _,w = trial(L,D-{f},f is not None)
        for key in set(u)|set(w):
            if u.get(key,0)!=w.get(key,0):
                changes[key]=changes.get(key,0)+1
    for (t,x),val in changes.items():
        assert x.bit_length()-1 <= H[1-t]
        assert val <= 5*(1+H[1-t])


rng=Random(91705)
for L in (2,4,6):
    edges=list(product(range(2),range(2,2**(L+1))))
    if L==2:
        groups=[{e for e,yes in zip(edges,z) if yes}
                for z in product((0,1),repeat=len(edges))]
    else:
        groups=[set(edges)]
        for _ in range(125):
            p=rng.uniform(.25,.96)
            groups.append({e for e in edges if rng.random()<p})
    for D in groups:
        test(L,D)
    print("height, configurations checked",L,len(groups))
for j in range(1,101):
    for p in (.125,.4,.5,.56):
        f=sum(comb(j,k)*p**(j-k)*(1-p)**k/(1+k) for k in range(j+1))
        assert abs(f-(1-p**(j+1))/((j+1)*(1-p))) < 1e-12
print("400 inverse-degree identities checked")
