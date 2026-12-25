"""Parameter slack, smooth localization cost and seam signs."""
from fractions import Fraction as F
from itertools import product
from math import sin,cos,pi
delta=F(1,32)
r=delta/2
nu=F(1,2**40)
a=nu
assert nu**2*2**20<=a and a*a<=nu/2**36
assert r*r/4096/nu==2**16 and r*r/16/nu==2**24
# 4^(4/L) <= 4, 19 choices, exp(2+2^-22) < 27, e > 2
assert 4*19*27<2**12 and 2**16-12>1024
p=F(1,2**49)
limit=(F(1,2)-delta)*(1-p)-8*F(1,2**24)-2*(delta+10/(64*delta**2*2**20))
assert limit>F(1,3)
print('lower bound on the limiting amplitude',limit)
for L in (4,6,8,10,12):
    for e in product((-1,1),repeat=L):
        gauge=[1]
        for sign in e[:-1]:gauge.append(gauge[-1]*sign)
        assert all(gauge[j]*gauge[j+1]*e[j]==1 for j in range(L-1))
        assert gauge[-1]*gauge[0]*e[-1]==(-1)**e.count(-1)
    angles=[pi*(j+1)/(2*(L+1)) for j in range(L)]
    norm=energy=0.
    for bits in product((0,1),repeat=L):
        a=1.
        for b,t in zip(bits,angles):a*=sin(t) if b else cos(t)
        norm+=a*a
        for j in range(L):
            v=1.
            for k,(b,t) in enumerate(zip(bits,angles)):
                v*=(cos(t) if b else -sin(t)) if k==j else (sin(t) if b else cos(t))
            energy+=v*v
    assert abs(norm-1)<1e-10 and abs(energy-L)<1e-10
    print(L,2**L,'patterns correct')
