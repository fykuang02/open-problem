"""Check the secular roots and a finite real Gaussian-coordinate rank-one test."""
from math import pi,sqrt,tanh
import numpy as np
def bisect(f):
    lo,hi=1.e-10,1.e3
    assert f(lo)>0 and f(hi)<0
    for j in range(100):
        x=(lo+hi)/2
        if f(x)>0:lo=x
        else: hi=x
    return (lo+hi)/2

rho=.4
for tau in (.35,1.,1.8):
    def infinite(lam):
        x=tau/(2*sqrt(lam))
        return (x/tanh(x)-1)/tau**2-1
    exact=bisect(infinite)
    j=np.arange(1,200001,dtype=float)
    approx=bisect(lambda l: np.sum(2/(4*pi**2*j*j*l+tau**2))-1)
    assert abs(approx/exact-1)<1.e-4
    for v,d,n2 in [(1.,1.,1),(.5,.5,1),(1.,1.,2),(.25,.25+.75*rho,5)]:
        j0=j[:54]
        b2=np.exp(-2*pi**2*.002**2*n2*j0*j0)/(4*pi**2*n2*j0*j0)
        b=np.sqrt(2*v*b2)
        U=np.outer(b,b)-tau**2*np.diag(d*b2)
        lam=np.linalg.eigvalsh(U)[-1]
        assert lam<=v*exact/n2
        assert abs(np.sum(2*v*b2/(lam+tau**2*d*b2))-1)<1.e-10
    beta=tau*tau*(1+rho)/(8*pi*exact)
    print("tau, locked exponent, isotropic exponent",tau,beta,2*beta)

# Real-space phase check against the signed sawtooth series.
x=(np.arange(16384)+.5)/16384
S=.5-x
for q in (1,2,7):
    assert abs(np.mean(S*np.sin(2*pi*q*x))-1/(2*pi*q))<1e-7
print("sawtooth coefficients passed")
