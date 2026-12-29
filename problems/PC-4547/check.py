import numpy as np
from scipy.optimize import brentq
from threadpoolctl import threadpool_limits
def solve(eig,weights):
    # eig are positive inverse rates after rescaling
    def f(u):
        return -np.log(-np.expm1(-u/eig)).sum()-np.log(2.)
    def g(b):
        return np.dot(weights,1/(1+(b*eig)**2))-.5
    tau=brentq(f,.001*eig.max(),100*eig.max())
    b=brentq(g,0,10/eig.min())
    return np.array([tau,eig.max(),b])
def pair(x,M):
    z=np.array([x,1-x])
    masses=np.array([1,M])/(x*(1-x))
    gram=np.minimum.outer(z,z)-np.outer(z,z)
    eig,v=np.linalg.eigh(gram*np.sqrt(np.outer(masses,masses)))
    p=(v.T@(np.sqrt(masses)*(1-z)))**2
    return solve(eig,p/p.sum())
with threadpool_limits(limits=1):
    for n in [5,9,17,27]:
        R=1+np.arange(1,n)**2
        B=np.diff(np.eye(n),axis=0)
        L=B.T@np.diag(1/R)@B
        z=np.arange(1,n)/n
        u=(np.arange(n)[:,None]<np.arange(1,n))-z
        G=(u*R)@u.T
        assert np.linalg.norm(L@G-(np.eye(n)-1/n))<1e-10
        lam,V=np.linalg.eigh(L)
        y=1/lam[1:]
        p=y*V[0,1:]**2
        t=solve(y,p/p.sum())
        for w in [0.4*t[2],t[2],3*t[2]]:
            q=G[0]
            approx=G[0,0]-w*w*q@G@np.linalg.solve(np.eye(n)+w*w*G@G,q)
            assert abs(approx-p@(1/(1+(w*y)**2)))<1e-8
    print("inverse and boundary resolvent checked on 4 chains")
    for M in [1,5,50,500]:
        t,lam,b=pair(1e-6,M)
        print("M",M,"scaled onset, width/transport, width/ramp",
              round(t/lam,6),round(b*lam,6),round(b*t/(2*np.pi),6))
    t,lam,b=pair(1e-6,500)
    assert b*lam>499 and b*t/(2*np.pi)>55
