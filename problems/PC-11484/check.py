"""Rational upper rounding for all radicals and a rational lower bound for ln(20)."""
from fractions import Fraction as F
from math import isqrt

def up(t):
    t = F(t)
    m = 10**10
    r = F(isqrt((t*m*m).numerator // (t*m*m).denominator) + 1, m)
    assert 0 <= t < r*r
    return r

q, eps = F(1,20), F(19,2000)
s = 1+q
d = (1-q)/s
a = d*d
c = 1/(3+a)
H = d*c
L = 1/H
k = 1/(2*c)
xi = 1-a
R = (1+up(xi))/d
h = c*up(1+F(3,7)*R*R)
sqrtD = c*(up(2*a+eps)+up(eps))
t = c*c*(1+a)*L
C = up(1/(3*xi)+t*t+F(3,7)*(t*R+H*R)**2+F(3,4)*(L*sqrtD/k)**2)
G = L*h*(up(F(3,7)/xi)+2*c+h)
rhs = C*up(eps)+G*eps
assert rhs < F(212,1000) < H*d
log20_lo = 2*sum(d**(2*j+1)/(2*j+1) for j in range(150))
bound = s/3*(2*d*log20_lo+2*a+eps)
assert bound > F(24736379,10**7)
print("epsilon per entry =", eps)
print("rounded up RHS %.10f, required >= %.10f" % (rhs,H*d))
print("rate gain =",eps*s/3)
print("certified lower bound > 2.4736379")
