"""Positive-source continuation, fixed hierarchy derivative and response."""
import numpy as np
from scipy.optimize import brentq

def test(R,tau,w,u):
    def data(a):
        # Q = a + R h, solve tau-wQ+u Q^2-u h^2/6=0
        A=u*(1-1/(6*R*R))
        B=w-u*a/(3*R*R)
        C=tau-u*a*a/(6*R*R)
        Q=2*C/(B+np.sqrt(B*B-4*A*C))
        h=(Q-a)/R
        q=a+np.arange(R+1)*h
        m=np.diff(np.r_[0.,u/w*(q[1:]+q[:-1]),1.])
        return q,m,h
    def residual(q,m):
        d=np.tril(q[:,None]-q[None,:],-1)
        return -2*tau*q+w*(2*(m@q)*q+(d*d)@m)-2*u*q**3/3
    def level(a):
        h=data(a)[2]
        return u/3*a*(4*a*a-h*h)
    Qc=2*tau/(w+np.sqrt(w*w-4*u*tau))
    a=brentq(lambda a:2*a-data(a)[2],0.,Qc,xtol=1e-17)
    q,m,h=data(a)
    assert abs(residual(q,m)).max()<2e-13 and min(m)>0
    for field2 in [1e-3*u*h**3,1e-5*u*h**3]:
        ap=brentq(lambda x:level(x)-field2,a,Qc,xtol=1e-17)
        am=brentq(lambda x:level(x)-field2,-.2*h,0,xtol=1e-17)
        assert ap>a and am<0
        for v in [ap,am]:
            z,n,_=data(v)
            assert abs(residual(z,n)-field2).max()<2e-13
    v=np.sqrt(m)
    s=u*h*h
    # Replicon transform directly from step differences, including q[R+1]=0
    qhat=np.cumsum((np.cumsum(m)*np.diff(np.r_[q,0.]))[::-1])[::-1]
    rep=-2*tau-2*w*qhat-2*u*q*q
    assert np.all(rep<0) and np.max(abs(rep/s+1/3))<1e-9
    K=2*w*np.outer(v,v)*np.minimum.outer(q,q)
    B=K-s*np.eye(R+1)/3
    J=np.array([residual(q+1j*e*1e-24,m).imag/1e-24 for e in np.eye(R+1)]).T
    assert abs(v[:,None]*J/v[None,:]-B).max()<1e-12
    low=np.linalg.eigvalsh(B)[0]/s
    assert low>2/3-1e-9
    err=0.
    for b in [-1/3,-.1,0,.1,1,100]:
        l=b/(1+np.sqrt(1+b))**2
        A=2*w*m[-1]/(u*h)
        c=(b-(b+A)*l)/(b+A-b*l)
        f=(1-c*l**(2*R))/(1+c*l**(2*R))/np.sqrt(1+b)
        exact=w*h*v@np.linalg.solve(K+s*b*np.eye(R+1),v)
        err=max(err,abs(f-exact))
        if b==-1/3:bare=f
    assert err<1e-9
    print(f"{R:3d}  {rep.max()/s:.7f}  {low:.7f}   {bare:.9f}   {err:.2e}")
for args in [(.15,1.,1.),(.24,1.1,.8)]:
    print('tau,w,u',args,'R   max_rep/s  min_long/s   wh*chi(0)  max_error')
    for R in (1,2,3,6,12,32,64):test(R,*args)
