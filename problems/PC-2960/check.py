from fractions import Fraction as F
from itertools import combinations

V = set(range(16))
N = {x: {x ^ (1 << i) for i in range(4)} for x in V}
patterns = []
for a in range(1, 5):
    for subset in combinations(sorted(V), a):
        A = set(subset)
        B = set.intersection(*(N[x] for x in A))
        assert len(A) * len(B) <= 4
        if len(A) * len(B) == 4:
            patterns.append((A, B))
# Every nonempty compatible A has at most four elements.
vertex = [p for p in patterns if min(map(len, p)) == 1]
assert len(vertex) == 32 and len(patterns) == 32 + 48
print("vertex", len(vertex), "face", len(patterns) - len(vertex))

def coefficient(P, d):
    value = F(0)
    for A, B in (P, P[::-1]):
        for x in V - A:
            value += F(len(N[x] & B), len(B)) ** (2*d) / len(A)
    return value * 4**d / 2

for d in (2, 5, 11, 25):
    values = sorted({coefficient(P, d) for P in patterns})
    assert values == [2, 3]
    assert all(coefficient(P, d) == (3 if P in vertex else 2) for P in patterns)
    print("dimension", d, "scaled coefficients", *values)

def distance(A, B):
    return 1 - F(len(A & B), max(len(A), len(B)))

sep = min(max(distance(A, B) for A, B in zip(P, Q))
          for P, Q in combinations(vertex, 2))
print("minimum separation", sep)
assert sep >= F(1, 2)
for d in range(2, 60):
    assert 1 - F(6*7**(d-1), 7**d+1) + F(2, 100) < sep
print("interior overlap test passed")
