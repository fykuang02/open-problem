"""Deterministic interlacing/row checks, plus conditional Gaussian score tests."""
import numpy as np
from scipy.integrate import quad
from math import exp,sqrt,pi
rng=np.random.default_rng(90550)

def chi(u):
    x=min(max(2*u-1,0.),1.)
    return x*x*(3-2*x)
def dchi(u):
    x=min(max(2*u-1,0.),1.)
    return 12*x*(1-x)

# The row and spectral steps work for arbitrary real symmetric matrices.
tested=0
for trial in range(60):
    n=15
    x=np.triu(rng.standard_cauchy(size=(n,n))/n)
    H=x+x.T-np.diag(np.diag(x))
    b=.06
    r=np.zeros((n,n))
    for i in range(n):
        for j in range(n):
            rest=np.delete(abs(H[i]),j)
            lo,hi=0.,b
            for step in range(48):
                mid=(lo+hi)/2
                if np.minimum(rest,mid).sum()<=b:
                    lo=mid
                else:
                    hi=mid
            r[i,j]=lo
    t=np.minimum(r,r.T)
    A=H*np.vectorize(chi)(abs(H)/t)
    assert np.max(abs(H-A).sum(axis=1))<=2*b+1e-10
    lam,U=np.linalg.eigh(H)
    active=(lam>=.4)&(lam<=1.6)
    Z=int(sum(active))
    P=U[:,active]@U[:,active].T
    m=[]
    for i in range(n):
        sub=np.delete(np.delete(H,i,0),i,1)
        e=np.linalg.eigvalsh(sub)
        m.append(int(sum((e>=.4)&(e<=1.6))))
    m=np.array(m)
    assert np.all(abs(m-Z)<=1)
    assert (P*A).sum() >= (.4-2*b)*Z-1e-10
    assert ((P*A).sum(axis=1)@m >= .4*Z*(Z-1)-2*b*Z*(Z+1)-1e-9)
    tested+=int(Z>=2)
print(f"60 row and compression checks passed, {tested} with at least two levels")

# A single off-diagonal Gaussian coordinate, with the rank-two subtraction.
K=np.array([[.3,0.,.4],[0.,.8,-.6],[.4,-.6,-.1]])
for sigma,r in [(.16,.2),(1.3,.5),(3.,.1)]:
    def terms(g):
        x=sigma*g
        u=abs(x)/r
        c=chi(u)
        q=c+u*dchi(u)
        H=K.copy()
        H[0,1]=H[1,0]=x
        lam,V=np.linalg.eigh(H)
        primitive=np.arctan(lam).sum()-np.arctan(np.linalg.eigvalsh(K)).sum()
        derivative=2*(V[0]*V[1]/(1+lam**2)).sum()
        weight=exp(-g*g/2)/sqrt(2*pi)
        return weight*np.array([x*c*derivative,(g*g*c-q)*primitive,g*g*c-q])
    points=[-r/sigma,-r/(2*sigma),0.,r/(2*sigma),r/sigma]
    vals=[quad(lambda g:terms(g)[i],-12.,12.,points=points,epsabs=1e-11)[0] for i in range(3)]
    assert abs(vals[0]-vals[1])<1e-9 and abs(vals[2])<1e-9
    print(f"conditional scale={sigma:g}, derivative and score both {vals[0]:.7f}")
