"""Check a tube detour, the induction margins, and lattice rate scaling."""
from fractions import Fraction as F
from itertools import product
from math import exp, log, sqrt

# Bound h/8 by sqrt(sh)/64 for s/h >= 64.
cost = F(3, 2)*(F(1,32)**2 + (F(1,32)+F(1,64))**2)
assert F(11,8)-cost > 1
assert F(3,4)-F(1,8)-2*F(1,32) > F(1,2)
assert (1-F(1,256))*128/32 > 1
print("worst detour / h <=", cost)
for d in range(1, 7):
    a=F(2,d+1)
    assert a*F(d+1,2)==1
    print("d", d, "log exponent for vanishing <=", F(1)/a)

# Count actual candidates for a two-dimensional horizontal tube at s/h=64.
for h in (16, 32, 64):
    s = 64*h
    starts = (s//2-(s+2)//3+1)*(2*(h//4)+1)
    steps = [(x,y) for x,y in product(range(h,2*h+1),range(-h,h+1))
             if (x-3*h//2)**2+y*y <= (h//8)**2]
    assert all(h <= x+abs(y) <= 2*sqrt(2)*h for x,y in steps)
    intensity = starts*sum((x+abs(y))**(-5) for x,y in steps)
    print("h", h, "opportunities", starts*len(steps),
          "P(edge cost <= h/4) %.8f" % (1-exp(-h*intensity/4)))
