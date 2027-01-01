"""Exact finite geometry margins and dyadic width-area lower sums."""
from fractions import Fraction as F

eta = F(1, 1000)
a = eta/2
assert F(2, 5) + eta < F(1, 2)
assert F(4, 5) - F(2, 5) < F(1, 2)
assert F(4, 5) - F(1, 2) > F(1, 10)
assert (2*eta-a)/(4*eta**2) == 3/(8*eta)
for m in (4, 16, 64, 128):
    q = a*a / 2**m
    T = F(1, 8)/(16*q)
    area = F(0)
    for i in range(m):
        hi = a/2**i
        lo, v = hi/2, q/hi
        assert v <= a and hi*v == q
        area += (hi-lo)*v
    assert 8*T*q == F(1, 16) and area == m*q/2
    print("dyadic depth", m, "certified area/q", area/q)
