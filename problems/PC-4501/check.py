from fractions import Fraction as F
from itertools import combinations

L = 4
match = []
for dim in range(2):
    for bit in range(2):
        edges = []
        for i in range(L):
            for j in range(L):
                if (i,j)[dim] % 2 == bit:
                    x = i*L+j
                    y = ((i+1)%L)*L+j if dim==0 else i*L+(j+1)%L
                    edges.append((x,y))
        match.append(edges)
checked = 0
least = {}
for w in range(1,2**16 - 1):
    count = [sum(((w>>i)^(w>>j)) & 1 for i,j in edges) for edges in match]
    empty = [j for j,c in enumerate(count) if not c]
    for c in count:
        if not c:
            continue
        for h in range(1,len(empty)+1):
            for _ in combinations(empty,h):
                assert c >= 2**h >= 2*h
                least[h] = min(least.get(h,16),c)
                checked += 1
assert least == {1:2,2:4,3:8}
print('matching tests',checked,'minimum mismatches',sorted(least.items()))
r = F(4,5)
f = lambda x: 1-x+r*r*x*x/2-r*r
assert f(F(415,1000)) > 0 > f(F(416,1000))
print('qubit exclusion cutoff in (0.415,0.416)')
