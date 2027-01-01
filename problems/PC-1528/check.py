"""Exact finite checks. Use integer costs with distinct subset sums."""
from functools import lru_cache
from itertools import combinations

V = range(9)
pairs = [(i, j) for i, j in combinations(V, 2)
         if (i // 3 == j // 3 or i % 3 == j % 3)]
items = [(i,) for i in V] + pairs
adj = {i: [j for j in V if tuple(sorted((i, j))) in pairs] for i in V}
price = {p: (((i * 17 + 2) % 41) + 1) * 2**30 + 2**i
         for i, p in enumerate(items)}
# Isolate a near tie of the middle vertex and a neighbor.
for p in pairs:
    if 4 in p and p != (3, 4):
        price[p] += 100 * 2**30

@lru_cache(None)
def match(s):
    if not s:
        return [(0, ())]
    i = min(s)
    return sorted((cost + price[p], (p,) + parts)
                  for p in items if i in p and s.issuperset(p)
                  for cost, parts in match(s.difference(p)))

def partner(parts, i):
    return next(p for p in parts if i in p)

all_m = match(frozenset(V))
best, opt = all_m[0]
gap = [min(v - best for v, a in all_m if partner(a, i) != partner(opt, i))
       for i in V]
for val, parts in all_m:
    changed = [i for i in V if partner(parts, i) != partner(opt, i)]
    assert all(val - best >= gap[i] > 0 for i in changed)
    for t in sorted(set(gap)):
        assert len(changed) * t <= sum(g <= t for g in gap) * t + 9 * (val - best)
print("Odd torus configurations and gap levels", len(all_m), len(set(gap)))

# All possible boundary deletions in a fixed star with low central price.
for p in pairs:
    if 4 in p:
        price[p] += 100 * 2**30
match.cache_clear()
for bits in range(16):
    s = frozenset({4} | {j for i, j in enumerate(adj[4]) if bits >> i & 1})
    m = match(s)
    baseline = match(s - {4})[0][0]
    scores = {p: price[p] + match(s.difference(p))[0][0] - baseline
              for p in items if 4 in p and s.issuperset(p)}
    assert min(scores, key=scores.get) == (4,)
    for cost, pieces in m:
        assert cost >= baseline + scores[partner(pieces, 4)]
print("Boundary restrictions and conditioned savings", 16)
