"""Exact D4 average rank lower bound. Chamber boxes are counted by orbits."""
from itertools import combinations_with_replacement
from math import factorial, prod
from fractions import Fraction

m = 64
counts = [0] * 5
for indices in combinations_with_replacement(range(m), 4):
    d, h, b, a = indices
    if a + b + 2 > m:
        continue
    s = sum((j + 1)**2 for j in indices) + 2*m*m
    def active(t):
        return 50*(s - 2*m*t) < 63*m*m
    r = 1 + sum(active(a+j) for j in (b, h, d))
    if r == 3 and active(b+h):
        r = 4
    mult = prod(factorial(indices.count(v)) for v in set(indices))
    counts[r] += 192//mult
assert sum(counts) <= m**4
rank = 1 + sum(Fraction((j-1)*c, m**4) for j, c in enumerate(counts))
print("Box weights per rank 1 through 4, denominator", m**4, counts[1:])
print("Mean rank at least", rank, float(rank))
assert rank > Fraction(3339, 1000)
assert Fraction(63,50)*Fraction(22,7) < 4
gap = (Fraction(330,100)-4*Fraction(4,100))/2 - Fraction(3,2)
print("Guaranteed exponent gap", gap)
assert gap == Fraction(7,100)
