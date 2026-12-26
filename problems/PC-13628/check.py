"""Finite deterministic checks of merger accounting, optimization and paths."""
from collections import deque
from fractions import Fraction as Q
from itertools import product

edges = [(i, i+1) for i in range(8) if i % 4 != 3] + [(i, i+4) for i in range(4)]
squares = [(0, 3, 6, 7), (2, 5, 8, 9)]


def count(mask):
    labels = list(range(8))
    for i, (a, b) in enumerate(edges):
        if mask >> i & 1:
            u, v = labels[a], labels[b]
            labels = [u if z == v else z for z in labels]
    return len(set(labels))


counts = [count(m) for m in range(1 << len(edges))]
pairs = strict = 0
for high in range(len(counts)):
    low = high
    while True:
        extra = high ^ low
        saved = sum(bool(extra >> j & 1) and all(low >> k & 1 for k in path)
                    for j, *path in squares)
        assert 0 <= counts[low]-counts[high] <= extra.bit_count()-saved
        pairs += 1
        strict += int(saved > 0)
        if low == 0:
            break
        low = (low-1) & high
print("ordered ladder pairs", pairs, "with guaranteed savings", strict)

sizes = {1: Q(1, 4), 3: Q(1, 6), 7: Q(1, 5), 23: Q(2, 9)}
for j in range(101):
    budget = Q(j, 250)
    left, gained = budget, Q(0)
    for s in sorted(sizes, reverse=True):
        z = min(sizes[s], s*left)
        gained += z
        left -= z/s
    dual = min(t*budget + sum(a*max(0, 1-Q(t, s)) for s, a in sizes.items())
               for t in [0, *sizes])
    assert dual == gained
print("primal and dual agree for 101 budgets")

for d in (3, 4, 5):
    for r in range(1, 4):
        y = (1,) + (0,)*(d-1)
        dist = {y: 0}
        todo = deque([y])
        while todo:
            a = todo.popleft()
            for i, change in product(range(d), (-1, 1)):
                b = a[:i]+(a[i]+change,)+a[i+1:]
                if any(b) and abs(b[i]) <= r and b not in dist:
                    dist[b] = dist[a]+1
                    todo.append(b)
        assert len(dist) == (2*r+1)**d-1 and max(dist.values()) <= d*r+3
    print("detours verified in dimension", d, "through radius 3")
