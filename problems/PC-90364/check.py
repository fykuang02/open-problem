"""Tests of flux and the pulled-back Haar density."""
import numpy as np
from scipy.integrate import solve_ivp
pi=np.pi
def system(n,alpha,x,t):
    c=np.cos(alpha)
    beta=pi/2-alpha
    E=np.vstack((np.eye(n-1),-np.ones(n-1)))
    def rhs(t,w):
        z=w[:n]
        R=w[n:-1].reshape(n-1,n-1)
        f=np.cos(np.roll(z,-1)-beta)-np.cos(np.roll(z,1)+beta)-2*c*np.sin(z)
        J=np.diag(-2*c*np.cos(z))
        k=np.arange(n)
        J[k,(k+1)%n]=-np.sin(np.roll(z,-1)-beta)
        J[k,(k-1)%n]=np.sin(np.roll(z,1)+beta)
        assert max(abs(J.sum(axis=0)))<1e-12
        D=J[:-1]@E
        assert abs(np.trace(D)-np.trace(J))<1e-12
        return np.r_[f,(D@R).ravel(),-np.trace(J)]
    r=solve_ivp(rhs,(0,t),np.r_[E@x,np.eye(n-1).ravel(),0.],method='DOP853',atol=2e-13,rtol=2e-13)
    assert r.success
    a=r.y[:,-1]
    assert abs(sum(a[:n]))<1e-11
    assert abs(np.linalg.det(a[n:-1].reshape(n-1,n-1))*np.exp(a[-1])-1)<1e-10
    # a[-1] is log density at output from unit input.
    return a[:n-1],a[-1]
for n in (5,8,13):
    for alpha in (2*pi/5,1.37,pi/2):
        x=np.sin(1.72*np.arange(n-1))+.35
        y,L=system(n,alpha,x,.74)
        xx,LL=system(n,alpha,y,-.74)
        assert abs(LL+L)<1e-10 and max(abs(xx-x))<1e-10
        if alpha==pi/2: assert abs(L)<1e-12
        for a in np.eye(n-1):
            d=system(n,alpha,y+1e-5*a,-.74)[1]
            assert abs(d-LL)<=1e-5*np.exp(3*.74)
print("Nine forward/backward variational and normalized density checks passed.")
# At t=0 both shifted angles are Haar. E|cos U - cos V|=8/pi^2.
v=np.cos(2*pi*np.arange(1024)/1024.)
q=np.mean(abs(v[:,None]-v[None,:]))/(2*pi)
assert abs(q-4/pi**3)<1e-6
print("Flux quadrature %.7f, exact %.7f"%(q,4/pi**3))
