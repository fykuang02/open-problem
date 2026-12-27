"""Finite consistency checks for the two estimates."""
from fractions import Fraction as F
from itertools import product, permutations
from math import dist

for d in range(2,33):
    for j in range(1,80):
        delta=F(j,80*(2*d-1))
        beta=(1-(d-1)*delta)/(1+delta)
        assert beta>F(1,2)
        assert d-(d+1+delta)/(1+delta)==-beta
        assert 2*d-(2*d+1+delta)==-1-delta
        assert 1-(d+1)/F(d)<0
print("power balances",31*79)

# Enumerate simple source-to-target paths in a complete six-site graph.
pts=[(0,0),(1,0),(1,1),(2,1),(2,-1),(3,0)]
edges=list((i,j) for i in range(6) for j in range(i+1,6))
w={e:F((7*i+13*j+3*i*j)%19+1,7) for e in edges for i,j in [e]}
paths=[]
for n in range(5):
    for middle in permutations(range(1,5),n):
        seq=(0,)+middle+(5,)
        paths.append([tuple(sorted(z)) for z in zip(seq,seq[1:])])
count=0
for e in edges:
    avoid=min(sum(w[g] for g in p) for p in paths if e not in p)
    via=min(sum(w[g] for g in p if g!=e) for p in paths if e in p)
    for i in range(1,19):
        x=F(i,11)
        costs=[sum(x if g==e else w[g] for g in p) for p in paths]
        assert min(costs)==min(avoid,via+x)
        if via+x!=avoid:
            assert (e in paths[costs.index(min(costs))])==(via+x<avoid)
        count+=1
print("conditional min identities",count)

for C in range(1,101):
    A=20*C+10
    assert A>11*C and A-(4*C+1)>1
    for m in range(3,100):
        # Cumulative time has m full blocks plus one incomplete block.
        assert m*(A+2*C)+A<=2*m*(A+2*C)
print("separation and time budgets",100*97)
