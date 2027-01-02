"""Rational brackets for TWO matches in the limiting light-layer equations."""
from fractions import Fraction as F
from math import isqrt

gamma, tau = F(1,4), F(1,4)
M, bm = F(1), F(-2,9)
C = M-bm
target = F(-78,100)
def potential(t,h):
    return h*t*t/2+t**3/3-t**4/4

def reduced(u):
    p = tau*u+F(9,4)*(1-2*tau)*u**2+F(9,2)*tau*u**3
    return (M+u)*(p-(1-gamma))-target

def data(u,d):
    # Solve the global mass equality before checking the slopes.
    h = (M+d*target+(1-gamma)*d*u)/(1-(1-gamma)*d)-C
    jump = d*(C+h+u)
    assert C+h-jump>0 and h-jump < bm < h < 0
    assert C+h-(1-gamma)*jump == M+d*target
    return h,jump

def sign(u,d):
    h,jump = data(u,d)
    z = 1+4*h
    scale = 10**40
    k = isqrt(z.numerator*scale**2//z.denominator)
    lo = (1+F(k,scale))/2
    hi = (1+F(k+1,scale))/2
    # E=Y^3(3Y-2)/12 is increasing here.
    assert lo>F(2,3)
    shift = potential(u+tau*jump,h-jump)-potential(u,h)
    if lo**3*(3*lo-2)/12+shift>0:
        return 1
    assert hi**3*(3*hi-2)/12+shift<0
    return -1

for d in (F(1,1000), F(1,10000), F(1,100000)):
    means = []
    for l,r in ((6,11),(15,21)):
        a,b = F(l,100), F(r,100)
        assert reduced(a)*reduced(b)<0
        sa = sign(a,d)
        assert sa*sign(b,d)<0
        for _ in range(45):
            u = (a+b)/2
            if sign(u,d)==sa:
                a = u
            else:
                b = u
        h,jump = data(a,d)
        means.append(h)
        assert abs(reduced(a)) < 5*d
        print("d0",float(d),"u",float(a),"scaled disk excess",float((h-bm)/d))
    assert means[1]>means[0]>bm
print("Passed exact sign and mass checks for the limiting system.")
