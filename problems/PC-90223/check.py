"""Rational checks for the XY two-scale upper bound. No simulation."""
from fractions import Fraction as F
from collections import defaultdict
from itertools import product
from math import factorial


def shift(x, axis, sign):
    y = list(x)
    y[axis] += sign
    return tuple(y)


# Fourier coefficients of the first M+1 terms of the geometric series.
# Iterate with integers, factoring out 12 at each step.
s = {(0, 0, 0): 2, (1, 0, 0): -1, (-1, 0, 0): -1}
a = s.copy()
for m in range(17):
    if m in (0, 2, 4, 8, 12, 16):
        low = F(sum(t**3 for t in a.values()), 12**(3*(m+1)))
        assert sum(a.values()) == 0
        if m == 0:
            assert low == F(1, 288)
        print("M = %2d  A >= %s  floor to 6 places %d/1000000" %
              (m, low, int(low*10**6)))
    b = defaultdict(int)
    for x, v in a.items():
        b[x] += 6*v
        for j in range(3):
            for sign in (-1, 1):
                b[shift(x, j, sign)] += v
    for x, v in s.items():
        b[x] += (12**(m+1))*v
    a = b
assert low > F(3,100)

# Exponential of the mixed Taylor series, coefficient of t^3 s^3.
terms = defaultdict(F)
for length in (1,2,3):
    for ij in product(product((1,2,3), repeat=2), repeat=length):
        if sum(x for x,y in ij) != 3 or sum(y for x,y in ij) != 3:
            continue
        w = F(36, factorial(length))
        for x,y in ij:
            w /= factorial(x)*factorial(y)
        terms[tuple(sorted(ij))] += w
assert terms == {((3,3),):1, ((1,1),(2,2)):9, ((1,2),(2,1)):9,
                 ((1,1),(1,1),(1,1)):6}
print("Mixed derivative coefficients", sorted(terms.values()))

# Energy identity for the third coefficient, retaining the fourth moment.
q = F(1,3)
assert 3*q*q/24 == F(1,72)
assert 3*q**3/24-15*q**3/360 == q**3/12
assert (-q+3*q/2)/6 == F(1,36)
print("Energy and score-ratio coefficients verified.")
