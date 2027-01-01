"""Rational enclosures of the constants in the surface argument."""
from fractions import Fraction as F

R, r, A = F(914,1000), F(1,2), F(59,10)
assert (R+r)**2 < 2
harnack = 1/R+(1+r/R)**2/r
assert harnack < F(5881,1000)
print("Surface constant", float(harnack))
# Lower and upper bounds on exp(-x), x >= 0, via reciprocal Taylor.
def bounds(x):
    term = s = F(1)
    for k in range(1, 101):
        term *= x/k
        s += term
    assert x < 102
    return 1/(s+term*x/101/(1-x/102)), 1/s

# 3.14 < pi < 22/7, sqrt(pi) < 1.773
pi0 = F(314,100)
root = F(1773,1000)
assert root**2 > F(22,7)
th = 2*root*bounds(pi0**2/4)[1]/(1-bounds(2*pi0**2)[1])
assert th < F(31,100)
v = 1-F(31,100)**3
for i in range(20,60):
    x, y = F(i,20), F(i+1,20)
    upper = 1-2*bounds(y*y)[0]+2*bounds(4*x*x)[1]
    v += (1-upper**3)/20
assert v/root > F(84,100)
print("Checkerboard lower estimate", float(v/root))
a, b = F(1,4), F(1,2)
penalty = ((b-b*b)-(a-a*a))*F(2,3)
assert penalty == F(1,24)
margin = F(999,1000)*F(67,10)-F(1,1000)+F(84,100)-A-F(4,3)-6*penalty
assert margin > 0
print("Pinning slack for widened interval", margin)
