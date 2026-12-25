"""Tests of the clique surgery, allowing the two external neighbours to coincide."""
from math import comb
from itertools import combinations

def edge(a,b):
    assert a!=b
    return (a,b) if a<b else (b,a)

def switches(z,E,m):
    def adj(a):
        return {i+j-a for i,j in E if i==a or j==a}
    C=set(range(z+1))
    degree=[len(adj(a)) for a in range(m)]
    assert min(degree)==max(degree)==z
    steps=0
    same=0
    for i,j in combinations(sorted(C),2):
        if (i,j) in E:continue
        common=adj(i)&adj(j)-C
        x=min(common or adj(i)-C)
        y=min(common or adj(j)-C)
        same+=int(x==y)
        forbid=C|{x,y}|adj(x)|adj(y)
        bad=forbid|set().union(*(adj(a) for a in forbid))
        assert len(bad)<m
        c=min(set(range(m))-bad)
        d=min(adj(c))
        delete={edge(i,x),edge(j,y),edge(c,d)}
        add={(i,j),edge(x,c),edge(y,d)}
        assert delete<=E and not add&E and len(delete)==len(add)==3
        E=(E-delete)|add
        assert [len(adj(a)) for a in range(m)]==degree
        steps+=1
    assert all(adj(i)==C-{i} for i in C)
    return steps,same

for z in range(3,9):
    minimum=(3*z+3)*(z+1)+1
    blocks=(minimum+2*z-1)//(2*z)
    m=2*z*blocks
    # Regular bipartite circulant with overlapping external neighbourhoods.
    E={edge(i,m//2+(i+j)%(m//2)) for i in range(m//2) for j in range(z)}
    steps,same=switches(z,E,m)
    assert steps==comb(z+1,2) and same>0
    print("degree",z,"vertices",m,"switches",steps,"equal neighbours",same)

# Exact non-backtracking counts inside a clique.
for z in (3,4,7):
    D={(0,b):1 for b in range(1,z+1)}
    for L in range(2,51):
        D={(a,b):sum(D.get((c,a),0) for c in range(z+1) if c!=b)
           for a in range(z+1) for b in range(z+1) if a!=b}
        assert sum(D.values())==z*(z-1)**(L-1)
print("all clique endpoint counts verified through length 50")
