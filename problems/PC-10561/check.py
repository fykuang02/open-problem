"""Check residuals by direct time/space finite differences and by period quadrature."""
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

def test(a,c):
    F=lambda y: 2*y-y**3-(c**2/a**3)
    u=(2/3)**.5
    lo=brentq(F,0,u,xtol=1e-15)
    hi=brentq(F,u,2**.5,xtol=1e-15)
    # y=lo+(hi-lo)*sin(theta)^2 removes both endpoint singularities.
    Y=lambda t: lo+(hi-lo)*np.sin(t)**2
    integ=lambda f: quad(lambda t: (4*f(Y(t))/
        np.sqrt(a*(Y(t)+lo+hi))),0,np.pi/2,epsabs=1e-12,epsrel=1e-12)[0]
    P=2*integ(lambda y:1)
    mean=2*integ(lambda y:1-y*y)/P
    assert abs(mean-1/3)<1e-11
    def rhs(z,q):
        y,v,phi=q
        return v,a/8*(2-3*y*y),-c/(a*y*(2-y*y))
    sol=solve_ivp(rhs,[0,P],[lo,0,0],rtol=1e-12,atol=1e-13,method='DOP853',dense_output=True)
    assert sol.success
    def spin(z,t):
        y,v,phi=sol.sol(z-c*t)
        phi-=3*a*a*t/4
        r=y*np.sqrt(2-y*y)
        return np.stack((r*np.cos(phi),r*np.sin(phi),1-y*y),axis=-1)
    def residual(h):
        z=np.linspace(.02*P,.98*P,501)
        def flux(x):
            p=(spin(x+h,0)-spin(x-h,0))/(2*h)
            return (p*p).sum(axis=-1)[:,None]*np.cross(spin(x,0),p)
        rt=(spin(z,h)-spin(z,-h))/(2*h)
        rx=(flux(z+h)-flux(z-h))/(2*h)
        return np.linalg.norm(rt+rx,axis=-1).max()
    err=[residual(h) for h in [2e-3,1e-3]]
    print("a, c",a,c,"axial period",format(P,'.9g'),"axial mean",format(mean,'.12g'),
          "max residuals",*[format(z,'.4g') for z in err])
    assert err[1]<1e-4 and err[1]<.6*err[0]
for v in [.5,-.75,.94]:test(1.,v)
print("PASS. Diagnostic tests only.")
