"""Exact lower bound on the gain. A decimal dimer comparison is separate."""
from fractions import Fraction as F
from itertools import product
from math import log, pi

cut = 10
s = F(0)
count = 0
for j in product(range(-cut, cut+1), repeat=3):
    if not any(j) or len({x % 2 for x in j}) != 1:
        continue
    count += 1
    s += F(1, sum(x*x for x in j)**3)
# (2/9)*6*(3/(4*pi))**2*16 = 12/pi**2
lower = 12*F(7,22)**2*s
assert lower > F(55,100)
print("Vectors used:", count)
print("Gain lower bound rounded down to 6 decimals:", (10**6*lower//1)/10**6)
a = 1/(3*pi**2)
print("Prior dimer comparison, approximate:", round(-log((1-4*a)*(1-a)**2)/4, 8))
