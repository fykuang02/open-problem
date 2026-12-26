"""Independent bond configurations on a five-layer nearest-neighbour tube."""
from itertools import product
from collections import deque
from math import log

# Layer i consists of (i,0,0), (i,1,0), (i,0,1).
edges = [(i, i+3) for i in range(12)]
edges += [(3*i, 3*i+j) for i in (1, 2, 3) for j in (1, 2)]
adj = [[] for _ in range(15)]
for k, (a, b) in enumerate(edges):
    adj[a].append((b, 1 << k))
    adj[b].append((a, 1 << k))


def path_masks(x, step):
    if x//3 == step:
        return [0]
    def gen(start, seen, mask):
        if start//3 == step:
            yield mask
            return
        for y, edge in adj[start]:
            if y not in seen:
                yield from gen(y, seen | {y}, mask | edge)
    return list(gen(x, {x}, 0))


def count_union(masks):
    # Boolean upward closure on edge sets, with independent fair bonds.
    bits = bytearray(1 << len(edges))
    for m in set(masks):
        bits[m] = 1
    for j in range(len(edges)):
        r = 1 << j
        for lo in range(0, len(bits), 2*r):
            for k in range(lo, lo+r):
                bits[k+r] |= bits[k]
    return sum(bits)


def costs(bits):
    dist = [0]*3+[99]*12
    q = deque(range(3))
    while q:
        u = q.popleft()
        for v, edge in adj[u]:
            new = dist[u]+int(not bits & edge)
            if new < dist[v]:
                dist[v] = new
                q.append(v)
    return min(dist[-3:])


N = 1 << len(edges)
both = []
for x in (6, 7, 8):
    left = path_masks(x, 0)
    right = path_masks(x, 4)
    pairs = [a|b for a, b in product(left, right) if a & b == 0]
    p, q, d = map(count_union, (left, right, pairs))
    assert d*N <= p*q
    both += pairs
    print("middle vertex", x, "left, right, disjoint counts", p, q, d)
cross = count_union(both)
zero = 0
for mask in range(N):
    # Two disjoint half-tubes need not have compatible open endpoints.
    missing = sum(not (mask & (7 << j)) for j in (0, 3, 6, 9))
    t = costs(mask)
    assert t >= missing
    zero += (t == 0)
assert zero == cross
print("open crossings", cross, "out of", N)
# Verify the log-radius estimate, with b chosen as an integral multiple of log 2.
q, b, A = 3, 2, 4
radius = 2
bound = log(radius)
for j in range(5):
    radius = A*2**(b*(j+1))*radius**q
    bound += (log(A+1)+b*(j+1)*log(2))/q**(j+1)
    assert log(radius)/q**(j+1) <= bound
print("shell bounds, disjoint witnesses and recurrence checks passed")
