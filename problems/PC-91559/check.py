"""Exact arithmetic for displacement summation and the inherited exponent margins."""
from fractions import Fraction as F

# Two successive refinement levels have weights at most 1 and 3/4
# times the first, and the next pair is halved.
assert F(3,4)**2 > F(1,2)
assert (1 + F(3,4))/(1 - F(1,2)) == F(7,2)
g = [6-F(s,200) for s in range(1174)] + [F(0)]
jump = max(a-b for a,b in zip(g,g[1:]))
cost = 3-21*jump
assert 8*cost>1
slack = min(20*min(2,v)+min(2,v-2)-5*v for v in g[:-1])
assert slack == F(4,25)
print("dyadic displacement multiplier <= 7/2")
print("shared-line cost exponent", cost, "net exponent slack", slack)
