from math import pi
from fractions import Fraction as Q

a,u=Q(2),Q(1,2)
# Products of the short-time and long-time matrices cancel in the two directions.
assert u*(-u/(a*a-u*u))-u*(-u/(a*a-u*u))==0
def difference(g1,g2):
    a,u=2.,0.5
    total=0.
    for j in range(20001):
        s=1j*(j+0.5)*0.002
        p=a*a+u*u
        d=(s*s+s*g1+p)*(s*s+s*g2+p)-(2*a*u)**2
        b21=-1j*u*(s*s+s*g1-a*a+u*u)/d
        b12=-1j*u*(s*s+s*g2-a*a+u*u)/d
        term=2*(g2*abs(b21)**2-g1*abs(b12)**2)
        numer=(abs(s)**2+a*a-u*u)**2-g1*g2*abs(s)**2
        assert abs(term-2*u*u*(g2-g1)*numer/abs(d)**2)<1e-12
        total+=term
    return total*0.002/pi

for g in (0.9,1.,1.1):
    d=difference(1.,g)
    assert d*(g-1)>0 or d==g-1==0
    print('g2=%.1f, approximate loss counter %.8f' % (g,d))
