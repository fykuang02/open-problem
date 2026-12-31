"""Rational interval checks, no floating point used in comparisons."""
from fractions import Fraction as F
from math import factorial
b = sum(2*F(1,3)**(2*j+1)/(2*j+1) for j in range(10))
assert F(".69314") < b and b + 3*F(1,3)**21 < F(".693148")
assert 2*F(355,113)**2*F(".693148")/F("1.73205") < F("7.9")

def exp_neg(x):
    # Even and odd Taylor polynomials bracket exp(-x).
    p = F(1)
    for i in range(22,0,-1):
        p = 1-x*p/i
    return p-x**23/factorial(23), p

cut = F("1.65")
c = F("1.17")
ratios = []
for i in range(101):
    a,b = F(i,100), F(i+1,100)
    den = (1+exp_neg(2*(cut-b))[1])/2+2*c*exp_neg(cut-b)[1]/(3*(1+a*a/6))
    ratios.append((1+a*a/6)/den)
print("minimum phase multiplier enclosure", float(min(ratios)))
assert min(ratios) > c
def prefactor(x):
    return F(".69314")**2*(1+x/F("7.9"))/F("1.052")
# use the lower Taylor bound to the kth power
# with rounding down after every multiplication
N, scale = 10000, 10**16
step = exp_neg(F(1,N))[0]
r = scale
lower = prefactor(4)
for i in range(4*N):
    r = r*step.numerator//step.denominator
    a = F(i,N)
    val = prefactor(a)*(1+(1 if a < cut else c)*F(r,scale))
    lower = min(lower,val)
print("cost lower enclosure", float(lower))
assert lower > F(".6580")
print("PASS rational phase and cost estimates")
