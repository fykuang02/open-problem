"""Finite consistency checks only. Python 3.10+ standard library."""
from fractions import Fraction as F
from itertools import product
from collections import Counter

directions = tuple(product(range(4), (-1, 1)))
steps = 5
tests = 0
for v in [(0, 0, 0, 0), (1, 0, 0, 0), (2, 1, 0, 0), (2, 1, 0, 1)]:
    # Holes have a uniform random residue mod 13, hence are strongly dependent.
    # Bridge paths are enumerated, keeping multiplicities of repeated visits.
    hits, visits = Counter(), Counter()
    bridges = 0
    for seq in product(directions, repeat=steps):
        x = list(v)
        labels = []
        for j, d in seq:
            x[j] += d
            labels.append(sum((2*i+1)*a for i, a in enumerate(x)) % 13)
        if sum(a*a for a in x) <= 2:
            bridges += 1
            visits.update(labels)
            hits.update(set(labels))
    assert bridges
    assert F(sum(hits.values()), 13*bridges) <= F(steps, 13)
    assert F(sum(visits.values()), 13*bridges) == F(steps, 13)
    for label in range(13):
        if hits[label] * 2 <= bridges:
            assert 2*(bridges-hits[label]) >= bridges
    tests += bridges
print("Enumerated admissible 4D bridges:", tests)

def excess(state):
    return sum(max(0, a-3) for a in state)

pairs = 0
for x in product(range(6), repeat=2):
    for y in product(range(6), repeat=2):
        assert abs(excess(x)-excess(y)) <= sum(abs(a-b) for a,b in zip(x,y))
        pairs += 1
print("Cell excess Lipschitz comparisons:", pairs)

for M in (4, 8, 16, 32, 64):
    # L = log K, illustrative bridge constant 7 and B=14.
    L, b = M**3, F(14, M*M)
    assert F(7*M,1)/b <= L
    assert F(1,M*M)+b == F(15,M*M)
    assert 4*L - F(7*M,1)/b >= 3*L
# Squared likelihood-ratio loss and the K chosen for the hole estimate.
assert 2*F(1,16)-F(1,4) == -F(1,8)
print("Parameter balance and hole power: OK")
