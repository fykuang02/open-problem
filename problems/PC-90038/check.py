from fractions import Fraction as Q
from math import factorial

a = Q(26,25)
lo,hi = Q(141421356,10**8),Q(141421357,10**8)
assert lo**2<2<hi**2
P = lambda t: Q(128,127)*(1+Q(63,64)*t*t+Q(45,128)*t+Q(225,4096)+Q(9,512))
R = lambda t: (8+6*t*t)/7
bound = lambda t: (a+(lo-a)*t)**2
assert (hi-a)**2 < min(Q(126,127),Q(6,7))
for j,coef in [(0,Q(63,64)),(2,Q(15,128)),(4,Q(9,128))]:
    assert factorial(j)*(Q(1,4**j)-Q(1,64*2**j)) == coef
assert Q(15,128)**2*4 == Q(225,4096)
for t,poly in [(Q(0),P),(Q(1,10),P),(Q(1,10),R)]:
    assert bound(t)>poly(t)
    print('endpoint slack at least',bound(t)-poly(t))
assert R(Q(1))==2
c = Q(27,32)
assert c > (hi-a)**2
ratio2 = a*a*c/(c-(hi-a)**2)
assert ratio2 < Q(113879,100000)**2 < Q(243,184)
print('universal factor < 1.13879')
