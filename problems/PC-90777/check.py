"""Local exhaustions and exact activity-1/2 calculation."""
from fractions import Fraction as F
from itertools import product
from collections import Counter

directions = ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1))


def add(a, b):
    return tuple(x+y for x, y in zip(a, b))


def adj(a):
    return [add(a, b) for b in directions]


a, b = (0, 0), (1, 0)
patch = sorted((set(adj(a)) | set(adj(b)))-{a, b})


def good(m, x, y):
    if m[x] == m[y]:
        return False
    ring = adj(x)
    j = ring.index(y)
    others = (ring+ring)[j+1:j+6]
    return all(m[p] != m[q] for p, q in zip(others, others[1:]))


count = Counter()
for spins in product((0, 1), repeat=len(patch)):
    m = {**dict(zip(patch, spins)), a: 1, b: 0}
    if not (good(m, a, b) and good(m, b, a)):
        continue
    counts = []
    by_dir = [0, 0, 0]
    for x in (a, b):
        same = [i for i, y in enumerate(adj(x)) if m[y] == m[x]]
        possible = [i for i, y in enumerate(adj(x)) if good(m, x, y)]
        assert len(same) in (2, 3)
        assert len(possible) == (1 if len(same) == 2 else 3)
        assert len({i % 3 for i in possible}) == len(possible)
        counts.append(len(same))
        for i in same:
            by_dir[i % 3] += 1
    assert sorted(counts) == [2, 3]
    assert by_dir == [1, 2, 2]
    count[tuple(counts)] += 1
assert count == {(2, 3): 1, (3, 2): 1}
print("two ordered endpoint patterns", sorted(count.items()))

# Sum over one color, treating all unblocked vertices of the other independently.
L = 6
B, C = [[x for x in product(range(L), repeat=2) if (2*x[0]+x[1]) % 3 == color]
        for color in (1, 2)]
nb = [{(i % L, j % L) for i, j in adj(b)} & set(C) for b in B]
assert all(len(x) == 3 for x in nb)
total = empty = 0
edge = min(nb[0])
near = {i for i, x in enumerate(nb) if edge in x}
for bits in product((0, 1), repeat=len(B)):
    chosen = {i for i, u in enumerate(bits) if u}
    forbidden = set().union(*(nb[i] for i in chosen))
    free = set(C)-forbidden
    weight = lambda k: 2**(24-len(chosen)-k)*3**k
    total += weight(len(free))
    if near.isdisjoint(chosen):
        empty += weight(len(free-nb[0]))
gain = F(empty, total)  # all 36 edges are equivalent, 2z=1
assert gain > F(16, 117)
print("L=6 trial kinetic gain per site in units t", gain, f"{float(gain):.8f}")
print("rigorous lower bound", F(16, 117))
print("lower direction fraction in constrained ground sectors", F(8, 117))
print("minimum number-sector density", F(1, 3)+F(16, 117)/6)
