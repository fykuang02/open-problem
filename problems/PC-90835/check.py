"""Check counting constants and contour identities for a finite test family."""
from itertools import combinations, product
from fractions import Fraction as Q
from collections import defaultdict, Counter

# The saddle's second derivative estimate and the two-minus exponent.
assert (Q(3, 4) / 6) ** 2 / (6 * 90) < Q(1, 180) ** 2
assert 18 * Q(1, 180) == Q(1, 10)
assert Q(10, 6)**3 < Q(11, 5)**2
assert 2*(10-Q(11, 5)) > Q(31, 2)
assert Q(12**2 * 78 * 2, 1) < Q(8, 3)**11
assert Q(12**2 * 2 * 2, 1) <= Q(8, 3)**11
assert 11 * 96 < 4 * 300
assert (Q(16)-Q(1, 5)) > Q(31, 2)
print("rational bounds passed")


def toggled(spins, v):
    return spins.symmetric_difference({v})


def contours(spins):
    # Face indexed by doubled center. Dual edge indexed by doubled midpoint.
    faces = set()
    for v in spins:
        for i in range(3):
            for a in [-1, 1]:
                f = tuple(2*v[j]+a*(i == j) for j in range(3))
                faces.symmetric_difference_update([f])
    edges = defaultdict(set)
    for f in faces:
        for i in range(3):
            if f[i] % 2 == 0:
                for a in [-1, 1]:
                    e = tuple(f[j]+a*(i == j) for j in range(3))
                    edges[e].add(f)
    assert all(len(w) in (2, 4) for w in edges.values())
    g = defaultdict(set)
    for w in edges.values():
        for f in w:
            g[f].update(w)
    out = []
    while faces:
        root = faces.pop()
        con, stack = {root}, [root]
        while stack:
            for v in g[stack.pop()]:
                if v in faces:
                    faces.remove(v)
                    stack.append(v)
                    con.add(v)
        out.append(frozenset(con))
    return set(out)


box = list(product(range(2), repeat=3))
shell = set(product(range(3), repeat=3)) - {(1, 1, 1)}
states = [set(t) for i in range(len(box)+1) for t in combinations(box, i)]
states += [shell, shell | {(1, 1, 1)}]
tested, joined = 0, 0
for x in states:
    original = contours(x)
    for c in original:
        interior = {v for v in product(range(3), repeat=3)
                    if sum(f[0]%2 and f[0] > 2*v[0] and f[1:] == (2*v[1], 2*v[2])
                           for f in c)%2}
        assert len(c)**3 >= 216*len(interior)**2
        assert contours(x ^ interior) == original - {c}
        assert contours(interior) == {c}
    for v in box:
        after = contours(toggled(x, v))
        old, new = original-after, after-original
        tested += 1
        assert sum(map(len, new)) <= 6 + sum(map(len, old))
        if len(old) > 1 and len(new) == 1:
            joined += 1
print("shapes", len(states), "flips", tested, "mergers", joined)
assert joined > 0
