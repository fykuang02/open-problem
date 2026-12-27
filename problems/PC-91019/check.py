import numpy as np
from scipy.special import ndtri
from scipy.integrate import quad
from math import exp, pi, sqrt

def gauss(z):
    return exp(-0.5*z*z)/sqrt(2*pi)

grid=np.linspace(0,1,5001)
cap=np.minimum(3,1/np.sqrt(np.maximum(grid,1e-12)))
assert np.min(cap-np.sqrt(2)*(1.5-grid)) > -1e-13
assert np.min(1.5-grid-np.sqrt(2*(1-grid))) > -1e-13
print("capped weight and tangent inequalities passed on grid")
err=0
for r in (.01,.05,.08):
    for s in (r,.25,.5,.75,1-r):
        a=sqrt(s/(1-s))
        def B(x):
            z=ndtri(x)
            return 2*a*gauss(a*z)/gauss(z)
        def w(x):
            return sqrt((1-2*r)/(pi*(1-s)))*exp(-.5*(a*ndtri(x))**2)
        val=quad(w,0,1,epsabs=1e-11,epsrel=1e-11,limit=300)[0]
        err=max(err,abs(val-sqrt((1-2*r)/pi)))
        for x,y in ((.13,.19),(.31,.67),(.91,.74),(.45,.450001)):
            z=ndtri(x)
            T=(1-2*r)*gauss(z)*gauss(a*z)/sqrt(s*(1-s))
            assert abs(w(x)**2-B(x)*T)<1e-12
            b2=quad(lambda t:(1.6*(1-t)+.4*t)*B(x+t*(y-x)),0,1)[0]
            vals=[B(x+t*(y-x)) for t in np.linspace(0,1,201)]
            assert min(vals)-1e-11<=b2<=max(vals)+1e-11
assert err<1.e-9
print("15 Gaussian crossing integrals matched within 1e-9")
print("60 two-direction edge-curvature checks passed")
