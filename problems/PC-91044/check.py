"""One-sided checks by rational series. No external dependencies."""
from fractions import Fraction as F
from math import factorial

def exp_bounds(x):
    assert 0 < x < 6
    s=sum(x**k/factorial(k) for k in range(50))
    return s,s+x**50/factorial(50)/(1-x/51)

def atan_bounds(x):
    assert 0 < x < 1
    s=sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(50))
    return s,s+x**101/101

l1,u1=atan_bounds(F(1,5))
l2,u2=atan_bounds(F(1,239))
pi0,pi1=16*l1-4*u2,16*u1-4*l2
_, e=exp_bounds(F(1))
factor=F(4,5)+e/5
assert 5>(F(11128,10000)*factor)**4
assert (F(9,8)**6)*factor**4<5*F(10722,10000)**4
print("Theta >= 5^(1/4)/(0.8+e/5) > 1.1128, prefactor < 1.0722")

# atan(2) = pi/2 - atan(1/2)
a=pi0/2-atan_bounds(F(1,2))[1]
assert 5**29*exp_bounds(F(42,10)*a)[0]**10 > (F(11858,10000)*factor)**200
y0,y1=F(8660254037,10**10),F(8660254038,10**10)
assert y0**2<F(3,4)<y1**2
q0=1/exp_bounds(2*pi1*y1)[1]
q1=1/exp_bounds(2*pi0*y0)[0]
prod=(1+q0)*(1-q1**2/(1-q1))
assert prod>0
assert exp_bounds(pi1*y1/3)[1] < F(11856,10000)**2*2*y0*prod**4
print("42 percent paired labels force > 1.1858 in the limit, triangle < 1.1856")
