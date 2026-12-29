"""Audit both renewal designs. The tiny-gap integral is scaled before quadrature."""
from math import exp, log
from fractions import Fraction as F
from scipy.integrate import quad

A = F(1,8)
rho = F(1,128)
c = F(17,32)
d1 = F(1,16)
d2 = F(1,8)
for j in (0,F(3,32)):
    m = A*(c-d1/2)+A/2*(j+d1/2+d2/2)+rho*(1-c-j-d2/2)
    assert m < A
    assert A**2*(c-d1/2)==rho
    assert c+j+d2 <= F(3,4)
    assert 2*(A*A/16+7*A*A/64+A*rho/4)==3*rho/4
    print("plateau",j,"mass",m,"entropy coefficients",rho*j,rho*(1/d1+1/d2))

# Integral H(u) of (u-v)exp[-1/(v(d-v))] from 0 to u.
# v=u/(1+u*d*t) eliminates the singularity at v=0.
for d in (float(d1),float(d2)):
    prev = 0.
    for r in (128,512,2048):
        u = d/r
        def integrand(t):
            v=u/(1+u*d*t)
            return t*exp(-t+1/(d*(d-u))-1/(d*(d-v)))/(1+u*d*t)**3
        scaled = quad(integrand,0,80,epsabs=1.e-11)[0]
        log_gap = -1/(u*(d-u))+log(d**2*u**4*scaled)
        value = -u*log_gap
        assert abs(value-1/d) < (abs(prev-1/d) if prev else 1)
        prev = value
    print("step length",d,"scaled logarithm %.6f, limit %.0f"%(prev,1/d))
