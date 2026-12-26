"""Test orbit representatives and amplitudes by Boolean strings on a 3x3 torus."""
from itertools import product
from math import factorial

L = 3
V = list(product(range(L), repeat=2))
E = [(v, tuple((v[k]+(j == k)) % L for k in range(2))) for v in V for j in range(2)]
total = 0
for mask in range(2**len(V)-1):
    chosen = {v for i,v in enumerate(V) if (mask >> i) & 1}
    reached = set(V)-chosen
    parent = {}
    while len(reached) < len(V):
        for i,(u,v) in enumerate(E):
            if (u in reached) != (v in reached):
                c,p = (v,u) if u in reached else (u,v)
                reached.add(c)
                parent[c] = (p,i)
    codes = set()
    for bits in product((0,1),repeat=len(chosen)):
        a = dict.fromkeys(V,0)
        a.update(zip(parent,bits))
        z = [0]*len(E)
        for v,(u,i) in parent.items():
            z[i] = a[v]
        excluded = {i for u,i in parent.values()}
        for i,(v,u) in enumerate(E):
            if i not in excluded:
                z[i] ^= a[v]^a[u]
        for v,(u,i) in reversed(list(parent.items())):
            if u in parent:
                z[i] ^= z[parent[u][1]]
        assert z == [a[u]^a[v] for u,v in E]
        codes.add(tuple(z[i] for _,i in parent.values()))
        total += 1
    assert len(codes)==2**len(chosen)
for h in range(1,101):
    assert h**h <= 3**h * factorial(h)
print("all proper star subsets", 2**len(V)-1, "orbit strings", total)
print("parent-coordinate map bijective, tree circuit matched")
