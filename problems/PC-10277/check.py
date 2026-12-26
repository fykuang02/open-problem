"""Check the phase mixture against the exact XXZ kernel."""
from math import pi, exp, sqrt, log, cos, asinh
from scipy.integrate import quad
from scipy.optimize import brentq
import random

def sech(x):
    y=exp(-abs(x))
    return 2*y/(1+y*y)

def lhs(z,t):
    h=sqrt(z*z-t*t)
    return z+t*t/h*asinh(h/t)

def test(z,a,b,angle):
    p=1/(2-z)
    c=sqrt(z/p)
    M=2/(1+sqrt(1-c*c))
    d,e=1-c*a,1-c*b
    x=.5*log(d*e*p/(1-p))
    attenuation=sqrt((1-a*a)*(1-b*b)/(d*e))/M
    assert 0<=attenuation<=1+1e-10
    if attenuation:
        # Even density. Both signs of the shared frequency are used.
        f=lambda w:.5*sech(pi*w/2)*(cos(angle+w*x)+cos(angle-w*x))
        mix=quad(f,0,30,epsabs=2e-12,epsrel=1e-12,limit=300)[0]
    else:
        mix=0.
    pred=p*c*c*a*b+(1-p+p*d*e)*attenuation*mix/sqrt(2)
    target=z*a*b+sqrt((1-z)/2)*sqrt((1-a*a)*(1-b*b))*cos(angle)
    assert abs(pred-target)<2e-10

rng=random.Random(4231)
print('z           LHS       Bell lower      CHSH upper    LHS integral at lower')
for z in (.8,.9,.95,.98,.99,.999,.9999,.99999,.999999):
    lo=sqrt((1-z)/2)
    h=brentq(lambda t:lhs(z,t)-1,1e-15,z*(1-1e-8))
    print(f'{z:.6f}   {h:.8f}   {lo:.8f}      {sqrt(1-z*z):.8f}    {lhs(z,lo):.9f}')
    a0=sqrt(z*(2-z))/(2-z)
    for a in (0.,.5,a0,.999999999,1.):
        for b in (0.,.6,a0,.999999999,1.):
            test(z,a,b,rng.uniform(-pi,pi))
print('225 independent phase integrations or polar endpoint checks passed.')
