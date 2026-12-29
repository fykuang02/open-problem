"""Fourth remainder, thinning identities and a quadratic-contact threshold."""
from fractions import Fraction as F
from itertools import product
from math import pi,log,sqrt,prod
def mul(z,w):
    a,b=z
    x,y=w
    return a*x-b*y,a*y+b*x
def norm(z):
    return z[0]**2+z[1]**2
def inv(i,j):
    x,y=pts[i]
    a,b=pts[j]
    r=norm((x-a,y-b))
    return F(x-a,r),F(b-y,r)
pts=[(0,0),(1,0),(0,1),(2,1)]
terms=[mul(inv(0,i),inv(j,k)) for (i,j,k) in [(1,2,3),(2,3,1),(3,1,2)]]
pf=tuple(map(sum,zip(*terms)))
assert norm(pf)==F(13,20)
wick=sum(map(norm,terms))
assert wick==F(17,20)
print("M4 Wick R4",norm(pf),wick,norm(pf)-wick)
for n in (4,6,8):
    signs=[v for v in product((-1,1),repeat=n) if prod(v)==-1]
    for k in range(1,n+1):
        val=F(sum(prod(v[:k]) for v in signs),len(signs))
        assert val==(-1 if k==n else 0)
    for t in (1,2,8,32):
        prob=F(1,(2*t)**n)
        assert prob*t**n==F(1,2**n)
        assert prob*t**2<=F(1,2**n*t**2)
        assert prob*t**6<=F(t**2,2**n)
        if n==4:
            print("t, 4-atom variance, sixth",t,prob*t**2,prob*t**6)
for a in (0.02,0.5,4.7,130):
    c=pi*log(pi/a)-pi
    r=sqrt(pi/a)
    h=lambda x:a*x*x+c-2*pi*log(x)
    assert abs(h(r))<1.e-12
    assert min(h(r*2**(i/20)) for i in range(-60,61))>=-1.e-12
    assert h(r)-0.01<0
print("quadratic-contact threshold checks passed")
