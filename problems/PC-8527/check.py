"""Exact coefficient checks and a finite honeycomb surgery audit."""
from fractions import Fraction as F
from itertools import combinations
from random import Random

# 2*atanh(u) logarithm lower bound for u>=0.
u = F(9,31)
assert 4*sum(u**i/i for i in range(1,14,2)) > F(119,100)
assert F(11,20)**6 < F(28,1000)
assert F(119,100)/F(1028,1000)**12 - F(1,2)-F(29,1000) > F(3,10)
assert F(28,1000)/(1-F(28,1000)**3)<F(29,1000)
# sqrt(2) bounded from above, exp(z+0.30 z^2) from below.
root=F(14142135623731,10**13)
assert root**2>2
for n,x in [('0.01','0.541230'),('0.10','0.541537'),('0.25','0.542056'),
            ('0.50','0.542938'),('0.75','0.543843'),('0.99','0.544734')]:
    n,x=F(n),F(x)
    z=n*x**6
    v=z+F(3,10)*z*z
    margin=1+v+v*v/2+v**3/6+v**4/24-(2+root)**2*x**4
    print("n=%.2f  through %.6f  margin > %d e-10"%(n,x,margin*10**10//1))
    assert margin>0

# Label a honeycomb vertex by three incident dual faces.
dirs=((1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1))
def neigh(a):
    return [(a[0]+i,a[1]+j) for i,j in dirs]


def face(a):
    ns=neigh(a)
    vs=[tuple(sorted((a,ns[i-1],ns[i]))) for i in range(6)]
    return [tuple(sorted((vs[i],vs[(i+1)%6]))) for i in range(6)]


def edges(A):
    e=set()
    for a in A:
        e.symmetric_difference_update(face(a))
    return e


def loops(e):
    adj={}
    for a,b in e:
        adj.setdefault(a,[]).append(b)
        adj.setdefault(b,[]).append(a)
    assert all(len(v)==2 for v in adj.values())
    seen=set()
    components=0
    for a in adj:
        if a in seen:
            continue
        todo=[a]
        while todo:
            b=todo.pop()
            if b not in seen:
                seen.add(b)
                todo.extend(adj[b])
        components+=1
    return components


def subset(seq):
    for k in range(len(seq)+1):
        for a in combinations(seq,k):
            yield set(a)


rng=Random(8527)
small=[(0,0)]+neigh((0,0))
cases=polys=0
for inside in subset(small):
    cycle=edges(inside)
    if loops(cycle)!=1:
        continue
    polys+=1
    boundary=sorted(a for a in inside if cycle.intersection(face(a)))
    assert 4*len(boundary)>=len(cycle)-2
    forbidden=[]
    marks={}
    for a in boundary:
        j=next(j for j,e in enumerate(face(a)) if e in cycle)
        marks[a]=face(a)[j]
        ns=neigh(a)
        trip={a,ns[j-1],ns[(j+1)%6]}
        if trip<=set(boundary):
            forbidden.append(trip)
    # Random face sets allowed on the exterior, plus empty background.
    sites=set(v for edge in cycle for v in edge)
    candidates=[(x,y) for x in range(-3,4) for y in range(-3,4)
                if not sites.intersection(v for edge in face((x,y)) for v in edge)]
    backgrounds=[set(),edges([a for a in candidates if rng.randrange(2)])]
    for mask in subset(boundary):
        if any(t<=mask for t in forbidden):
            continue
        eA=sum(b in mask for a in mask for b in neigh(a))//2
        delta=edges(mask)
        for source in backgrounds:
            target=source^delta
            assert {a for a in boundary if marks[a] in target}==mask
            assert loops(target)<=loops(source)+len(mask)
            assert len(target)-len(source)<=6*len(mask)-2*eA
            cases+=1
print("polygon interiors, admissible mask/background tests",polys,cases)
