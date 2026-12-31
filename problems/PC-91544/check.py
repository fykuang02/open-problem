"""Exact finite-time test with singular S and nilpotent shifted generator."""
from fractions import Fraction as F
from math import factorial

# G=[[-2,1],[-1,0]], A skew, S=diag(2,0), (I+G)^2=0.
# f=(0,1), k=(1/2,1), Q=1/2. J=(a,b).
# At t, exp(tG)=exp(-t)*(I+t*(I+G)).
# Integral (t-u)e^-u [c+d*u] du =
# c*(t-1+e^-t) + d*(t-2+(t+2)*e^-t).
# Use Taylor enclosure via positive exp(t) and geometric tail.
def interval(t):
    n = 80
    partial = sum(t**i / factorial(i) for i in range(n + 1))
    tail = t**(n + 1) / factorial(n + 1) / (1 - t / (n + 2))
    return 1 / (partial + tail), 1 / partial

count = 0
for t in map(F, ['0.001','0.1','1','2','8','16']):
    lo, hi = interval(t)
    for a in range(-4,5):
        for b in range(1,6):
            c, d = a*a+b*b, b*b-a*a
            z = min((c+d*(t+2))*e for e in (lo, hi))
            lower = 2*(c*(t-1)+d*(t-2)+z)
            bound = t*t*b*b/(1+t/4)
            if lower < bound:
                raise ValueError((t,a,b))
            count += 1
print("PASS exact singular-dissipation tests:",count)
