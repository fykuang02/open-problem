"""Lower enclosure in Theorem 3, using exact rational endpoints."""
from fractions import Fraction as F
from math import isqrt

def root(x):
    n = 10**16
    y = F(x)*n*n
    l = isqrt(y.numerator//y.denominator)
    return F(l,n), F(l+1,n)

def log_bounds(x):
    # x in [1,4], log x = 2 atanh((x-1)/(x+1))
    x = F(x)
    assert 1 <= x <= 4
    z = (x-1)/(x+1)
    s = 2*sum(z**(2*k+1)/(2*k+1) for k in range(48))
    return s, s+2*z**97/97/(1-z*z)

def atan(x):
    assert 0 <= x < 1
    s = sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(64))
    return s, s+x**129/129

def angle(r):
    return atan(r[0])[0], atan(r[1])[1]

l,h = log_bounds(2)
pi4 = 4*atan(F(1,5))[0]-atan(F(1,239))[1]
a,A = root(F(1,3))
b,B = root(F(1,2))
r,R = root(F(4,3))
y,Y = root(2)
I = (2*l-2)*A+2*(r-1)-A*log_bounds(A+R)[1]+a*log_bounds(F(4,3))[0]/2+angle((a,A))[0]
J = l*(b-A-(angle((b,B))[1]-angle((a,A))[0])/2+pi4-angle((b,B))[1])
K = -3*h/2+y*log_bounds(1+y)[0]+pi4
assert min(I,J,K)>0
assert (I+J+K)/2 > F(7062922867,10**10)
print("lower endpoints, decimal display",*[float(u) for u in [I,J,K,(I+J+K)/2]])
