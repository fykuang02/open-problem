"""Finite checks only. Coordinates in the basis (1, exp(i*pi/3))."""
from fractions import Fraction as F
from itertools import combinations, product
from random import Random
from collections import defaultdict

# Two triangle expansions and maximum local opening probability.
z = F(2, 5)
x2 = (1+z)*(3+z)/3
assert 1 < x2 < 2
for labels in product((1, -1), repeat=3):
    cuts = [int(a != b) for a, b in combinations(labels, 2)]
    target = x2 ** (sum(cuts)//2)
    assert 1 + (x2-1)*sum(cuts)/2 == target
    assert sum((1+z*a)*(1+z*b) for a, b in combinations(cuts, 2))/3 == target
    assert all((x2-1)*u/(2*target) <= (1-1/x2)/2 for u in cuts)
print("triangle expansions and single-edge bound: 8/8")

def dist(p, c):
    x, y = (a-b for a, b in zip(p, c))
    return max(abs(x), abs(y), abs(x+y))

def euclidean2(p, c):
    x, y = (a-b for a, b in zip(p, c))
    return x*x+x*y+y*y

# Dual vertices are represented in units of 1/3.
def walls(minus):
    result = {}
    for x, y in minus:
        u = (x,y)
        for dx, dy in ((1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)):
            v = (x+dx, y+dy)
            if v in minus:
                continue
            a = (3*x+dx-dy, 3*y+dx+2*dy)
            b = (3*x+2*dx+dy, 3*y+dy-dx)
            result[tuple(sorted((u,v)))] = tuple(sorted((a,b)))
    return result

def loops(edges):
    adj = defaultdict(set)
    for a, b in edges:
        adj[a].add(b)
        adj[b].add(a)
    assert all(len(s)==2 for s in adj.values())
    while adj:
        a = root = next(iter(adj))
        loop = []
        prev = None
        while True:
            loop.append(a)
            prev, a = a, next(iter(adj.pop(a)-{prev}))
            if a == root:
                break
        yield loop

def encloses(loop, center):
    # Positive horizontal ray. No vertex has y = 0 relative to center.
    x,y = (3*t for t in center)
    hits = 0
    for (i,j),(u,v) in zip(loop,loop[1:]+loop[:1]):
        assert j != y
        if (j > y) != (v > y):
            numer = (i-x)*(v-j) + (u-i)*(y-j)
            assert numer != 0
            hits += numer*(v-j)>0
    return hits % 2

def outside_hidden(edge):
    return not any(all(k <= dist(u,c) <= 2*k for u in edge) for c in centers)

k = 6  # small deterministic switching geometry, no exponential estimate used
centers = ((0,0),(27,0))
regions = [{(x,y) for x in range(i-8,i+9) for y in range(-8,9)
            if dist((x,y),c)<=8} for c in centers for i in (c[0],)]
rng = Random(1539)
count = 0
saw_shared = False
for trial in range(30):
    minus = {(x,y) for x in range(-11,39) for y in range(-11,12)
             if trial == 0 or (trial > 1 and rng.randrange(2))}
    signs = set()
    for flips in product((0,1), repeat=2):
        s = minus.copy()
        for region, switch in zip(regions,flips):
            if switch:
                s ^= region
        w = walls(s)
        disclosed = {e for e in w if outside_hidden(e)}
        small, large = [1,1], [1,1]
        for loop in loops(w.values()):
            hit = [encloses(loop,c) for c in centers]
            if not any(hit):
                continue
            saw_shared |= all(hit)
            long = any(euclidean2(a,b) > (3*k//2)**2 for a,b in combinations(loop,2))
            for i,flag in enumerate(hit):
                if flag:
                    (large if long else small)[i] *= -1
        assert all(small[i]*large[i] == (1-2*(c in s)) for i,c in enumerate(centers))
        if not any(flips):
            base = (disclosed,small)
        assert (disclosed,small) == base
        signs.add(tuple(large))
        count += 1
    assert len(signs) == 4
assert saw_shared
print("polygon parity and fixed disclosure:", count, "configurations, 30 full sign orbits")
print("shared enclosing loop exercised:", saw_shared)
