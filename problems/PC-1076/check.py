"""Finite Galerkin identities and a trace-power check. Python + NumPy."""
from math import pi, asin
from itertools import combinations
import numpy as np

def finite_model():
    # Small symmetric set. Coupling fixed in the divided kinetic units.
    pts = np.vstack([np.zeros((1,3))]+[v*np.eye(3) for v in (.75,-.75,1.35,-1.35)])
    d=(pts**2).sum(axis=1)
    sea=(d<1.)
    n=int(sea.sum())
    t=d[sea].sum()
    h=np.diag(d)-.095*np.ones((len(d),len(d)))
    for s in [0.,.02,.1]:
        e,u=np.linalg.eigh(h-2*s*np.diag(d*sea))
        occ=u[:,:n]
        gam=occ@occ.T
        P=np.diag(sea.astype(float))
        exchange=np.sum((pts@pts.T)*gam**2)
        assert abs(exchange-t-2*np.sum(np.diag(gam-P)*sea*d))<1e-12
        trial=np.trace(h@gam)-(1-s)*t-s*exchange
        gap=e[:n].sum()-(1-2*s)*t
        assert abs(trial-gap)<1.e-11
        print("three-dimensional trial",s,round(float(trial),9))

def ci():
    k=np.arange(-3.,4.)*.7
    n=3
    states=list(combinations(range(len(k)),n))
    lookup={s:i for i,s in enumerate(states)}
    m=len(states)
    h=np.diag(k*k)-.16*np.ones((len(k),len(k)))
    h0=np.zeros((m,m))
    for col,s in enumerate(states):
        for j,b in enumerate(s):
            tmp=s[:j]+s[j+1:]
            for a in range(len(k)):
                if a in tmp: continue
                idx=sum(t<a for t in tmp)
                row=lookup[tmp[:idx]+(a,)+tmp[idx:]]
                h0[row,col]+=(-1)**(idx+j)*h[a,b]
    sea=int(np.argmin([sum(k[j]**2 for j in s) for s in states]))
    t=sum(k[j]**2 for j in states[sea])
    h0-=t*np.eye(m)
    corr=np.diag([sum(k[j] for j in s)**2-sum(k[j]**2 for j in s)+t for s in states])
    vals,U=np.linalg.eigh(h0)
    ref=np.linalg.eigvalsh(h0+.4*corr)[0]
    for s in (.01,.05,.15):
        e,w=np.linalg.eigh(h0+s*corr)
        u=w[:,0]
        static=u@h0@u
        assert e[0]>=(1-s/.4)*static+s/.4*ref-1.e-12
        hcut=.08
        bound=(static-vals[0]+hcut)*sum(U[sea]**2/(vals-vals[0]+hcut))
        assert u[sea]**2<=bound+1.e-12
        print("collinear complete basis",s,"weight / upper",round(float(u[sea]**2),8),round(float(bound),8))

def powers():
    for a in (.72,.95):
        target=asin(a)**2/pi**2
        term=a*a/pi**2
        total=term
        for j in range(2,1001):
            term*=a*a*(j-1)**2/(j*(j-.5))
            total+=term
        assert abs(total-target)<1.e-13
        last=0.
        for l in (6,12,24,48):
            step=.20
            v=np.arange(0,l,step)
            mat=step*a/(2*pi*np.cosh((v[:,None]-v[None,:])/2))
            rate=-np.log1p(-np.linalg.eigvalsh(mat)**2).sum()/l
            assert last<rate<target
            last=rate
        print("trace rate at length 48 / limit",a,round(float(last),8),round(target,8))
finite_model()
ci()
powers()
