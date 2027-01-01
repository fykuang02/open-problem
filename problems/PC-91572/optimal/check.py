"""Rational verification for PC-91572. No external packages."""
from fractions import Fraction as Q

def value(x):
    g, dg = Q(0), Q(0)
    for _ in range(4):
        assert x > g
        g = 1 / (x - g)
        dg = -(1 - dg) * g**2
    return x + g, 1 + dg

if not __debug__:
    raise RuntimeError("Enable assertions")
l, u = Q("2.044240"), Q("2.044241")
f, d = value(l)
assert d < 0 < value(u)[1]
L, B = Q("2.79580611246"), Q("2.79580611247")
assert L < f + (u - l)*d <= f < B
assert max(3*Q(".81"), 1/Q(".81") + 2*(f-l)) < L
r = Q(".496129")
assert 1+B**2 < ((1+r)/(1-r))**2
w = [Q(i,1000) for i in [900,752,714,644,490,0]]
rows = [3*w[0], 1/w[0]+2*w[1]] + [1/w[i]+w[1]+w[i+1] for i in range(1,5)]
assert B < Q(699,250) < max(rows) == Q(249593,89250)
print("Relaxed tree norm strictly between", L, "and", B)
print("Unit-activity base strictly below", r)
print("Largest prior row cost", max(rows))
