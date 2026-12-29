"""Small finite tests of marking, thinning and replacement times."""
from fractions import Fraction as F
from itertools import combinations
from math import exp, expm1

edges = [(0,1,2),(2,3,3),(0,2,9),(0,3,14),(1,2,3),(1,3,11)]
bridges = list(range(2, 6))
def shortest(removed):
    def paths(v, seen, length, used):
        if v == 3:
            yield length, used
            return
        for j, (u, w, c) in enumerate(edges):
            if j in removed or v not in (u, w):
                continue
            nxt = u+w-v
            if nxt not in seen:
                yield from paths(nxt, seen | {nxt}, length+c, used+[j])
    return min(paths(0, {0}, 0, []))

access = [3, 0, 5, 2]
order = sorted((c+edges[j][2], j) for c, j in zip(access, bridges))
removed = set()
for length, j in order:
    actual, path = shortest(removed)
    assert actual == length and set(path).intersection(bridges) == {j}
    removed.add(j)
print("ordered replacement times", [v for v, _ in order])
# Delete the first winner and keep the next path under independent thinning.
witness = {order[0][1]}
length, path = shortest(witness)
p = F(1, 20)
prob = F(0)
for r in range(5):
    for subset in combinations(bridges, r):
        if witness <= set(subset) and not set(path).intersection(subset):
            assert shortest(subset)[0] == length
            prob += p**r*(1-p)**(4-r)
assert prob == p*(1-p)
print("witness thinning probability", prob)
for rate in (0.001, 0.02, 0.12):
    for c in access:
        for h in (0, 1, 4, 7):
            distance = max(0, 13-c)
            exact = max(0, exp(-rate*2*h)-exp(-rate*distance))
            shifted = exp(-rate*2*h)*(-expm1(-rate*max(0, distance-2*h)))
            assert abs(exact-shifted) < 1e-14
print("marked hazard checks", 48)
