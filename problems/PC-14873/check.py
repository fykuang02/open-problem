"""Finite checks for profile, Gaussian rotation and nearest-cell smoothing."""
import numpy as np

rng=np.random.default_rng(847)
for n in [64,100,196]:
    w=np.sqrt(n)
    k=np.arccosh(1+1/(2*w*w))
    i,j=np.mgrid[1:n+1,1:n+1]
    J=np.cosh(k*(np.minimum(i,j)-.5))*np.cosh(k*(n+.5-np.maximum(i,j)))/(w*w*np.sinh(k)*np.sinh(k*n))
    D=np.diff(np.eye(n),axis=0)
    assert np.max(abs((np.eye(n)+w*w*D.T@D)@J-np.eye(n)))<2e-12
    b=4
    Q=np.arange(n//2,n//2+b)
    h=rng.normal(size=b)
    h/=np.linalg.norm(h)
    R=np.eye(b)-2*np.outer(h,h)
    d=J[Q,n//2-6]
    C=(R*d)@R.T
    assert np.isclose(np.linalg.det(C),np.prod(d))
    cost=.5*(np.trace(C/d[:,None])-b)
    print("N",n,"single-column relative entropy %.7f"%cost)
    assert 0<=cost<10*(b/w)**2

x=np.sort(rng.normal(size=23))
mids=(x[1:]+x[:-1])/2
A=.084
w=rng.random(len(x))
p=0.
for j,(l,r) in enumerate(zip(np.r_[-np.inf,mids],np.r_[mids,np.inf])):
    p+=w[j]*(min(A,r-x[j])+min(A,x[j]-l))
edges=np.unique(np.r_[x-A,x+A,mids])
q=0.
for l,r in zip(edges[:-1],edges[1:]):
    z=(l+r)/2
    i=np.argmin(abs(x-z))
    if abs(x[i]-z)<=A:
        q+=(r-l)*w[i]
assert abs(p-q)<1e-12
print("Clipped cell formula %.9f = %.9f"%(p,q))
