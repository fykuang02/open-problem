"""Geometric stiffness law, dipolar pullback, and low-band weight tests."""
import numpy as np
from math import sqrt
from numpy.polynomial.legendre import leggauss

def density(w):
    # uniform slack a in [0,.5], imbalance h in [-1,1]
    x,y=leggauss(48)
    k=w*w
    qmax=sqrt(np.expm1((-2/3)*np.log1p(-k)))
    q=qmax*x
    a=1-(1-k)*(1+q*q)**1.5
    h=q*(k-(1-k)*q*q)
    assert np.all((a>=0)&(a<=.5)&(abs(h)<1))
    # check both implicit transformations
    assert np.max(abs(q*(1-(1-a)/np.sqrt(1+q*q))-h))<1.e-14
    assert np.max(abs(1-(1-a)/(1+q*q)**1.5-k))<1.e-14
    return 2*w*k*qmax*(y@(1+q*q)**1.5)

def G(r):
    return np.cross(r,np.array([0.,0.,1.]))/(1+np.sum(r*r,axis=-1))[:,None]**1.5

def steps(z,q,m=80):
    # No image crossings in this local derivative check.
    for _ in range(m):
        z=z+sum(s*G(z-z[j]) for j,s in enumerate(q))/m
    return z

for w in (.2,.04,.008,.0016):
    print("frequency / density divided by fourth power",w,density(w)/w**4)
assert abs(density(.0016)/.0016**4-4*sqrt(2/3))<1.e-4

rng=np.random.default_rng(24)
for n in (6,13,31):
    z=rng.uniform(-1.,1.,(n,3))
    A=np.stack([G(z-r)for r in z],axis=-1)
    V=rng.normal(size=(n,3))
    q=rng.normal(size=n)
    eps=1.e-5
    derivative=(steps(z+eps*V,eps*q,12)-steps(z-eps*V,-eps*q,12))/(2*eps)
    assert np.max(abs(derivative-V-A@q))<1.e-7
    # Translation-free host proxy with a near-zero mode.
    Q=np.linalg.qr(np.diff(np.eye(n),axis=0).T)[0]
    U=np.kron(Q,np.eye(3))
    A=U.T@A.reshape(3*n,n)
    D=rng.normal(size=(len(A),len(A)))
    R=np.linalg.qr(D)[0]
    K=(R*np.geomspace(1.e-6,2.,len(A)))@R.T
    k=np.geomspace(1.e-5,.1,n)
    H=np.block([[K,K@A],[A.T@K,np.diag(k)+A.T@K@A]])
    W=np.vstack([-A,np.eye(n)])
    assert np.max(abs((H@W)[:-n]))<1.e-10
    assert np.max(abs(W.T@H@W-np.diag(k)))<1.e-10
    e,S=np.linalg.eigh(H)
    masses=np.sum(W**2,axis=0)
    slack=[]
    for i,x in enumerate(k):
        Y=S[:,e<=2*x]
        weight=Y[i-n]@Y[i-n]
        slack.append(weight-.25/masses[i])
        Z=S[:,(e>=x/(8*masses[i]))&(e<=2*x)]
        assert Z[i-n]@Z[i-n]>=.125/masses[i]-1.e-10
    print("size, min stiffness, least slack",n,e[0],min(slack))
    assert min(slack)>-1.e-10
