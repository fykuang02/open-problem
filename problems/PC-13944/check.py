"""Static peak, angular kernel, log constant and even-frequency eigenvalue checks."""
from math import sqrt, log, exp, pi, cosh, erfc, lgamma
import numpy as np
gamma=0.5772156649015329
const=gamma/2+log(2)-pi/4

def F(v):
    if v>20:
        z=0.5/v**2
        return z*(1-3*z+15*z**2-105*z**3+945*z**4)
    return 1-sqrt(pi)*v*exp(v*v)*erfc(v)

# Direct integral on log variable, not the polar expression.
z,w=np.polynomial.legendre.leggauss(160)
J=0.
for u,v in ((-30.,0.),(0.,5.)):
    J+=(v-u)/2*sum(weight*(F(exp((u+v+(v-u)*node)/2))**2-(v==0)) for node,weight in zip(z,w))
print("log correction",round(J,8),"target",round(const-gamma-2*log(2),8))
assert abs(J-(const-gamma-2*log(2)))<1.e-9

# Even functions on positive half of the grid. Truncation gives lower tests.
def top(h):
    m=int(5/h)
    p=np.arange(m)
    a=1/np.sqrt(2*p+1)
    values=np.array([F(k*h) for k in range(2*m)])
    K=(values[abs(p[:,None]-p)]+values[p[:,None]+p+1])*a[:,None]*a
    return np.linalg.eigvalsh(K)[-1]
errors=[]
for h in (.1,.04,.01,.005):
    e=top(h)
    print("scaled spacing, Ritz value, log-subtracted, limit",h,round(e,7),round(e-log(1/h),7),round(const,7))
    errors.append(abs(e-log(1/h)-const))
assert all(y<x for x,y in zip(errors,errors[1:]))

# Angular transform by a periodic mesh. No analytic coefficients used here.
def angular(P,l,H):
    th=np.arange(len(P))*2*pi/len(P)
    a=1-np.cos(th)
    phased=P*np.exp(-1j*l*th)
    ret=[H*np.mean(phased)]
    for v in (.5,1.,2.):
        ret.append(H*np.mean(phased*a/(a+(v/H)**2)))
    assert max(abs(np.imag(ret)))<1.e-8
    return np.real(ret)
th=np.arange(65536)*2*pi/65536
for x in (50,200,800):
    l=x-1
    ang=angular(np.exp(x*(np.exp(1j*th)-1)),l,sqrt(x))
    assert abs(ang[0]-sqrt(x)*exp(l*log(x)-x-lgamma(l+1)))<1.e-10
    err=max(abs(ang/ang[0]-[1,F(.5),F(1),F(2)]))
    print("ideal x, profile error",x,round(err,8))
    assert err<.01

for a in (0,1,2,4):
    star=1 if a<=1 else 1/a
    peak=1 if not a else (a/(1-exp(-a)))**2*star*exp(-a*star)
    for n in (64,255,1024):
        p=np.exp(-a*np.arange(n)/n)
        p/=p.sum()
        b=np.convolve(p,p)
        l=2*np.argmax(b[1::2])+1
        P=(np.fft.ifft(p,n=len(th))*len(th))**2
        ang=angular(P,l,n)
        assert abs(ang[0]-n*b[l])<1.e-9
        assert abs(l/n-star)<=3/n
        assert abs(ang[0]-peak)<5/n
    print("surface a, maximizing harmonic/n, scaled peak, limit",a,round(l/n,6),round(ang[0],7),round(peak,7))
