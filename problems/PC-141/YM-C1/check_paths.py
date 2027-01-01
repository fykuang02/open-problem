"""Finite checks of the index order and the first-visit averaging identity."""
from fractions import Fraction as F
from itertools import permutations
from math import factorial

if not __debug__:
    raise SystemExit("Assertions required.")

# Complete bipartite graph with two classes of six gives a finite
# six-regular walk. Unequal weights deliberately destroy symmetry of P.
sites = tuple(range(12))
neighbors = {i: tuple(j for j in sites if (i-j)%2) for i in sites}
free = set(sites)-{1,2,5}
weights = {(i,j):F(1+(i+j)%7,7) for i in free for j in neighbors[i] if j in free}
H = {i:1-F(i,200) for i in free}
L = {i:sum(w*w*H[j] for (k,j),w in weights.items() if i==k)/(6*H[i]) for i in free}
P = {(i,j):w*w*H[j]/(6*H[i]*L[i]) for (i,j),w in weights.items()}
assert all(sum(P[i,j] for j in neighbors[i] if j in free)==1 for i in free)
assert any(sum(P[j,i] for j in neighbors[i] if j in free)>1 for i in free)
a=F("0.7264")
b=9*a*a/4
for i in free:
    mass = {i:F(1)}
    for n in range(1,8):
        new = {}
        for target,x in mass.items():
            for source in set(neighbors[target]) & free:
                w=weights[target,source]
                assert a*a*w*w/16==b*L[target]*P[target,source]*H[target]/(6*H[source])
                new[source]=new.get(source,0)+x*P[target,source]
        mass=new
        assert sum(mass.values())==1
print("Directed derivative factors and reverse row sums verified.")

# On the four-cycle, enumerate all exposure orders independently of
# the pathwise computation. Degree two replaces six throughout this test.
vertices = tuple(range(4))
steps = {i:((i+1)%4,(i-1)%4) for i in vertices}
orders = list(permutations(vertices))
y=F("0.99965")
for start in vertices:
    paths = [(start,)]
    total=0
    for n in range(10):
        paths = [w+(j,) for w in paths for j in steps[w[-1]]]
        by_order=by_range=0
        for w in paths:
            visited=set(w[:-1])
            end=w[-1]
            by_order+=sum(all(order.index(end)<order.index(i) for i in visited)
                          for order in orders)
            if end not in visited:
                by_range+=F(1,len(visited)+1)
        assert F(by_order,factorial(4))==by_range
        total+=y**n*by_range/len(paths)
    assert total<=sum(y**(k-2)/k for k in range(2,5))
print("All 24 orders agree with first-visit weights, four starts, lengths 1 to 10.")
