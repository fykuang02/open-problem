"""Exact checks for single-edge interpolation. Python standard library."""
from fractions import Fraction as F
from math import factorial
from itertools import product


def mu(j):
    return F(0) if j % 2 else F(1, j+1)


def moments(coeff, t, degree, pmax):
    w = [F(t**i, factorial(i)) for i in range(degree+1)]
    return [sum(c*w[n]*mu(p+j+n) for j,c in enumerate(coeff) if c
                for n in range(degree+1)) for p in range(pmax+1)]


def check_transfer(x, y, step):
    cases = 0
    for a in range(step, len(x), step):
        for b in range(step, len(x)-a, step):
            r = a+b
            # The two sides of the allocation inequality to the power r.
            assert (x[a]*y[b])**r <= (x[r]*y[0])**a*(x[0]*y[r])**b
            cases += 1
    return cases


lower = sum(F(12**j, factorial(j)) for j in range(31))
assert lower > 72*(3*12+6)**2
print("K=12 Taylor lower bound on exp(K), rounded down:", int(lower))
print("Required ladder comparison:", 72*(3*12+6)**2)
# The integrand t has nonnegative power coefficients but is signed.
signed = moments([0,1],0,0,8)
assert signed[1]**2 > signed[0]*signed[2]
print("Signed zero-tilt determinant:", signed[0]*signed[2]-signed[1]**2)
# Small integer coefficient vectors and truncated exponential tilts.
count = 0
for t in (0,1,3):
    rows = [moments(poly,t,6,10) for poly in product((0,1), repeat=3)]
    for row in rows:
        for s in range(2,10,2):
            assert row[s]**2 <= row[s-2]*row[s+2]
    for x,y in product(rows,repeat=2):
        count += check_transfer(x,y,2)
print("Even allocation checks:", count)
# Enclose the actual exponential moments with a rational tail bound.
# W(t)=t^p, K=12, total tested powers at most eight.
cut = 80
err = F(12**(cut+1),factorial(cut+1))/(1-F(12,cut+2))
rows = [moments([0]*p+[1],12,cut,8) for p in range(8)]
for x in rows:
    for j in range(1,8):
        assert (x[j]+err)**2 < x[j-1]*x[j+1]
print("Certified log-convex adjacent triples:", len(rows)*7)
print("All-power allocation checks on Taylor moments:",
      sum(check_transfer(x,y,1) for x,y in product(rows,repeat=2)))
