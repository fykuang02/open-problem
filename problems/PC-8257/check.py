"""Checks a rescaled family of the deterministic constants used in the bounds."""
from math import pi,ceil,sqrt,exp,log
for p in (4,6,12):
    for R in (12,32,100,1000):
        K,c=20,1.
        a=.06
        V=R**3
        D=min(.25,(c/(2*K*V))**(1/p),a/2)
        h=R/ceil(1024*R/D)
        assert 4*pi*K*a**3+6*a/R<.5
        assert D/2048<=h<=D/1024
        assert D/16-h*sqrt(3)>D/64
        assert (1-sqrt(3)/8)>.0625
        assert D**(-p)/V <= max(.25**(-p)/V,2*K,(a/2)**(-p)/V)*(1+1.e-12)
        assert 2**(3-p)<1
    print("power",p,"final clearance",D,"cell side",h)
B=2
for h,d in [(0.5,.05),(.7,.2),(.33,.01)]:
    eta=d*d/(128*B*B)
    prefactor=16/(exp(1)*d*d)
    assert sqrt(4*B*B*eta+1/(2*exp(1)*prefactor))<d/2
    assert h-sqrt((h-d)*h)>=d/2
print("semigroup margin checks passed")
