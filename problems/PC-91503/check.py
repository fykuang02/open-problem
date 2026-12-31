from itertools import product
from collections import deque
def neigh(x,star=False):
    for d in product(range(-1,2),repeat=3):
        if (star and any(d)) or sum(map(abs,d))==1:
            yield tuple(a+b for a,b in zip(x,d))
def flood(x,S,star=False):
    C={x}
    q=deque(C)
    while q:
        for y in neigh(q.popleft(),star):
            if y in S and y not in C:
                q.append(y)
                C.add(y)
    return C
tiles=list(product(range(2),repeat=3))
def check(S,box):
    ext=flood((-1,)*3,box-S)
    B={x for x in S if ext.intersection(neigh(x))}
    assert flood(min(B),B,True)==B and len(B)**3>=len(S)**2
    for i in range(3):
        def project(A):return {x[:i]+x[i+1:] for x in A}
        assert project(S)==project(B)
n=0
for mask in range(1,256):
    S={x for i,x in enumerate(tiles) if mask>>i&1}
    if flood(min(S),S)==S:
        check(S,set(product(range(-1,3),repeat=3)))
        n+=1
check(set(product(range(3),repeat=3))-{(1,1,1)},set(product(range(-1,4),repeat=3)))
print(n,'connected subsets plus a hollow cube passed')
assert 26**2*2 < 2**16
