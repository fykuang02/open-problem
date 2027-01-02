"""Finite algebra and randomized geometry checks. Uses no molecular data."""
from fractions import Fraction as Q
from math import exp, hypot
from random import Random

# The potential in units y = (r/r_c)^2, divided by its core prefactor,
# is y^-6 minus the degree-2 Taylor polynomial of y^-6 at 1.
for j in range(1,101):
    y=Q(j,100)
    u=y**-6-1+6*(y-1)-21*(y-1)**2
    d=-6*y**-7+6-42*(y-1)
    dd=42*y**-8-42
    assert u>=0 and d<=0 and dd>=0
assert u==d==dd==0
rmax=Q(5,4)*Q(162,100)
for a in [Q(0),Q(1,4),Q(2,5)]:
    for eps in [Q(1,10),Q(1,1000)]:
        eta=(Q(5,6)-2*a)*(1-eps)/(rmax+eps)
        s=Q(7,12)+eta*(rmax+eps)/2
        assert s+a<1 and Q(7,6)+eta*(rmax+eps)-s+a<1
        assert 2-2*a>1
        c=eta*(1-2*eps)/2
        assert 0<c<(Q(5,12)-a)/rmax
        print("time exponent, tolerance, admissible strict c ceiling",float(a),float(eps),float(c))

rng=Random(5291)
rc=float(rmax)
eps=.15
R=8
k=1.3
def weight(x):
    return max(0,exp(-k*hypot(*x))-exp(-k*R))
def shift(x,r):
    while True:
        dx=rng.uniform(-r,r)
        dy=rng.uniform(-r,r)
        if hypot(dx,dy)<r:
            return x[0]+dx,x[1]+dy
for _ in range(30000):
    i=shift((0,0),R+rc)
    other=shift(i,eps)
    j=shift(i,rc)
    assert weight(i)+weight(other)<=2*exp(k*(rc+eps))*(weight(j)+exp(-k*R))
print("cutoff, time exponents and two-copy weight transfer passed")
