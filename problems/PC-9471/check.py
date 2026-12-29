"""Radial zero-mass calculation and independent exterior matching."""
import numpy as np
from math import pi,exp
from scipy.integrate import solve_ivp, quad
from scipy.special import kv
def data(r):
    t=1-r*r
    if t<.001:return 1.,0.
    phi=2*exp(-r*r/t)
    return exp(-phi),2*r*phi/(t*t)
def solve(mass):
    def rhs(r,z):
        w,f=data(r)
        u,y,p,q=z
        a=mass/2+1/r**2
        h=f+1/r
        return y,a*u-h*y,q,a*p-h*q-f/2
    eps=1.e-7
    sol=solve_ivp(rhs,(eps,1.),(eps,1.,0.,0.),rtol=1.e-12,atol=1.e-15,dense_output=True,method='DOP853',max_step=.01)
    u,y,p,q=sol.y[:,-1]
    k=np.sqrt(mass/2)
    slope=-1. if mass==0 else -1.-k*kv(0,k)/kv(1,k)
    c=(slope*p-q)/(y-slope*u)
    def g(r):
        u,_,p,_=sol.sol(r)
        return c*u+p
    norm=lambda fn: 2*pi*quad(fn,eps,1,epsabs=1.e-12)[0]
    S=norm(lambda r: g(r)*data(r)[1]*data(r)[0]*r)
    M=norm(lambda r: (1-data(r)[0])*r)
    if mass==0:return S,M,g(1.)
    inner=norm(lambda r:g(r)**2*data(r)[0]*r)
    outer=pi*g(1)**2*(kv(0,k)*kv(2,k)/kv(1,k)**2-1)
    return S,inner+outer
E,M,B=solve(0)
assert abs(4*pi*B-M-E)<1.e-9
Q=(2*pi*B-E/2)**2+(E/2)**2
print("D=1, zero-mass energy %.7f, dipole %.7f, log coefficient %.7f"%(E,B,pi*B*B+Q/(4*pi)))
prev=None
for mass in (1e-3,1e-5,1e-7):
    S,norm=solve(mass)
    gap=(E-S+mass*norm)/(2*mass)
    if prev is not None:
        ratio=(gap-prev)/(np.log(100)*pi*B*B)
        print("two-decade slope / first predicted contribution %.5f"%ratio)
        assert abs(ratio-1)<.01
    prev=gap
# Independent angular average for the free matrix source.
angles=np.arange(64)*2*pi/64
n=np.array([np.cos(angles),np.sin(angles)]).T
K=2*pi*B*n[:,:,None]*n[:,None,:]-E/2*np.eye(2)
assert np.max(abs((K*K).sum(axis=(1,2))-Q))<1.e-12
