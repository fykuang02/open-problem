"""Rational outward enclosures of the scalar estimates. No state sampling."""
from fractions import Fraction as F
from math import isqrt

def upper_sqrt(x):
    q = 10**10
    return F(isqrt(x.numerator*q*q//x.denominator)+1,q)

a, b, c, R = map(F, ('0.999','0.58','0.46','1.001'))
P = 24*(b-c)/(b**4-c**4)
assert P < 43 and P/(b-c) < 352 and P < 16*3
def S(d):
    z = d/a
    return (2-z)**4*(z*z+8*z+10)/(160*d)

assert 20*S(2*b) > 1
assert 1300*S(F('1.42')) > F('0.26')**-2
# Decreasing lens volume. Multiply by sup psi / a^3, cancel pi.
for j in range(11600,15810):
    d, e = F(j,10000), F(j+1,10000)
    assert (F('1.42')-d)/F('0.26') < 20*S(e)
    lens = P*(b+R-d)**2*(d*d+2*d*(R+b)-3*(R-b)**2)/(96*d*a**3)
    assert lens < 6*S(e)
print("4210 rational intervals for neighbor loss and overlap passed")
B = F('1.4')
mx = 0
for j in range(440):
    x = F(j+1,100000)
    y = F(440-j,100000)
    val = 156*x + F('2.99')*(upper_sqrt(43*y)+F('.14'))
    val += upper_sqrt(43*y*(2600*x+F('.000002')))
    val += (352/(4*B)+F('1.001')*43/B**2)*y
    mx = max(mx,val)
assert mx < F('2.75')
print("440 intervals on the loss simplex. Outward maximum",mx)
pi = F(355,113)  # classical upper bound
assert (2*F('1.00001'))**6*F(3,5)**3*(9*pi/4)**2 < F('2.99')**6
assert F('.89561')**3*4*pi/3 < F('1.444')**3
print("Kinetic multiplier and final comparison passed")
