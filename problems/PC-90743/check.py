"""Exact checks of the conditional density formulas and exponent inequalities."""
from fractions import Fraction as F

count = 0
for x in (F(-7, 2), F(-1), F(0), F(13, 5)):
    for S in (F(1, 20), F(1, 2), F(1), F(8)):
        y, real = S/(x*x+S*S), x/(x*x+S*S)
        b2 = y/(real*real+(1+y)**2)
        assert b2 == S/(x*x+(S+1)**2)
        if S >= 1:
            assert y <= 4*b2
        count += 1
print("root transform pairs", count)
for j in range(-99, 100):
    u = F(j, 100)
    eps = (1-u)/8
    h = (1+u)/2 + eps
    assert 0 < h < 1-eps and 2*h-1-eps > u
print("resonant windows", 199)
for j in range(-200, 301):
    q = F(j, 100)
    # Optimize q*u - (1+u)/2 over the closed interval of limiting slopes.
    assert max(-q, q-1) == -min(q, 1-q)
print("moment slopes", 501)

# Verify the squared two-generation estimate via weighted Cauchy-Schwarz.
# Since |Z_j|^2 = Y_j/S_j, (sum |Z_j|)^2 / S <= sum 1/S_j.
from itertools import product
cases = 0
for u, v, p, q in product((F(1, 9), F(1, 2), F(1), F(2), F(9)), repeat=4):
    # u,v are square roots of Y_j; p,q are square roots of S_j.
    assert (u/p+v/q)**2 <= (u*u+v*v)*(1/p**2+1/q**2)
    cases += 1
for k in range(2, 9):
    assert F(3,4)*k > 1
    for y in (k+1, 2*k+1, (k+1)**2):
        # y=x^(1/4). Bound relative to A.
        assert F(y,k+1)*y**3 + k*y**3 <= y**4
print("two-generation checks", cases, "threshold inequalities", 21)
