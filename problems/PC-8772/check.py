"""Exhaust two slabs, including the cut edges parallel to their interface."""
from heapq import heappush, heappop
from itertools import product
from math import isclose


def slab(x):
    return [(3*j+y, 3*j+y+3) for j in (x, x+1) for y in range(3)] + [
        (3*(x+1)+y, 3*(x+1)+y+1) for y in range(2)]


def graph(edges, w):
    a = [[] for _ in range(15)]
    for (u, v), t in zip(edges, w):
        a[u].append((v, t))
        a[v].append((u, t))
    return a


def distances(a, start):
    q = [(0, start)]
    d = [99999]*15
    d[start] = 0
    while q:
        t, i = heappop(q)
        if t == d[i]:
            for j, w in a[i]:
                if t+w < d[j]:
                    d[j] = t+w
                    heappush(q, (d[j], j))
    return d


def crossings(z):
    a = graph(slab(0), z)
    d = [distances(a, i)[6:9] for i in range(3)]
    i, j = min(product(range(3), repeat=2), key=lambda v: d[v[0]][v[1]])
    return d[i][j], i, j, d


weights = list(product((1, 5), repeat=8))
tables = {w: crossings(w) for w in weights}
edges = slab(0) + slab(2) + [(6, 7), (7, 8)]
count = total = square = strict_lo = strict_hi = 0
lhs = [0]*len(weights)
rhs = [0]*len(weights)
for i, u in enumerate(weights):
    f, _, a, c = tables[u]
    for j, v in enumerate(weights):
        g, b, _, d = tables[v]
        for w in product((1, 5), repeat=2):
            # No restriction on the number or direction of interface crossings.
            t = distances(graph(edges, u+v+w), 1)[13]
            lower = f+g
            upper = min(c[1][y]+d[y][1] for y in range(3))
            assert lower <= t <= upper
            assert t <= c[1][a]+sum(w[min(a,b):max(a,b)])+d[b][1]
            count += 1
            strict_lo += int(lower < t)
            strict_hi += int(t < upper)
            total += t
            square += t*t
            lhs[i] += t
            rhs[j] += t

n = len(weights)
assert sum(lhs) == sum(rhs) == total and count == 4*n*n
var = square/count-(total/count)**2
proj = sum((n*s-total)**2 for s in lhs+rhs)/(n*count**2)
assert 0 < proj <= var and strict_lo and strict_hi
assert isclose(sum(x*x for x in lhs), sum(x*x for x in rhs))
print("two three-row slabs, binary iid edge weights 1 and 5")
print("configurations", count, "strict lower", strict_lo, "strict upper", strict_hi)
print(f"variance {var:.9f}  sum of one-slab projection variances {proj:.9f}")
print("all interface and projection checks passed")
