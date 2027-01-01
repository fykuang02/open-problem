"""Exact transition count in the four-edge doubled basis."""
from itertools import product
from collections import defaultdict, Counter, deque

V = list(product(range(1, 5), repeat=4))
edges = defaultdict(set)
O = []
D = []
for v in V:
    def toggle(i, label):
        return v[:i] + (label,) + v[i+1:]
    for i, t in enumerate(v):
        for a, b in [(1, 2), (1, 3)]:
            if t in (a, b):
                edges[v].add(toggle(i, a+b-t))
    if v[0] in (2, 4):
        O.append((v, toggle(0, 6-v[0])))
    w = tuple((0, 3, 4, 1, 2)[t] for t in v)
    if sum(t in (2, 4) for t in v) % 2:
        D.append((v, w))
    else:
        edges[v].add(w)
dist = {}
for u in V:
    d = {u: 0}
    q = deque([u])
    while q:
        v = q.popleft()
        for w in edges[v]:
            if w not in d:
                d[w] = d[v]+1
                q.append(w)
    assert all((v in d) == ((v.count(4)-u.count(4)) % 2 == 0) for v in V)
    dist[u] = d

def costs(source, target):
    return Counter(min(dist[x][u]+dist[y][v] for u,v in source
                       if u in dist[x] and v in dist[y]) for x,y in target)

for label, a, b in [('X to star', O, D), ('star to X', D, O)]:
    c = costs(a, b)
    print(label, sorted(c.items()), "k =", max(c), "log exponent =", 2*max(c))
