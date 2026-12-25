"""Check the fixed-hopping unitary formulas by summing real Ito directions."""
import numpy as np
rng=np.random.default_rng(90680)
for n in (2,3,6):
    d=rng.uniform(.23,.76,n)
    D=np.diag(d)
    tau=lambda x:np.trace(x)/n
    adj=lambda x:x.conj().T
    m=tau(D)
    I=np.eye(n)
    r=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    r*=.86/np.linalg.norm(r,2)
    f,g=[np.diag(rng.uniform(-1,1,n)) for _ in range(2)]
    R=lambda F,G:tau(F@adj(r)@G@r)
    X=I-adj(r)@r
    T=I-r@adj(r)
    q=tau(D@X)
    b=tau(D@T)
    Y=X@adj(r)
    J=adj(r)@D@r
    Z=lambda F,G:tau(F@Y@G@adj(Y))
    A0=lambda F:tau(D@F)+R(F,D)
    A1=lambda G:tau(D@G)+R(D,G)
    dirs=[]
    O=np.zeros_like(r)
    for i in range(n):
        for j in range(n):
            for z in (1,1j):
                W=np.zeros_like(r)
                W[i,j]=z*np.sqrt(d[i]*d[j]/(2*n))
                dirs.append((O,O,W))
                if i<j:
                    A=W-adj(W)
                    dirs.extend([(A,O,O),(O,A,O)])
        A=np.zeros_like(r)
        A[i,i]=1j*d[i]/np.sqrt(n)
        dirs.extend([(A,O,O),(O,A,O)])
    dy=np.zeros_like(Y)
    dx=np.zeros_like(X)
    dr=np.zeros_like(X)
    cov=np.zeros_like(X)
    qxx=[np.zeros_like(X) for _ in range(3)]
    br=0
    for A,B,C in dirs:
        W=A+C@r
        h=adj(C)+B@r-r@W
        k=-h@W
        V=-adj(h)@r-adj(r)@h
        F=-adj(k)@r-adj(r)@k-adj(h)@h
        y=V@adj(r)+X@adj(h)
        dr+=k
        dx+=F
        dy+=F@adj(r)+V@adj(h)+X@adj(k)
        cov+=y@g@adj(y)
        for j in range(3):
            qxx[j]+=V@np.linalg.matrix_power(X,j)@V
        br+=np.trace(V).real**2
    def eq(l,r):
        np.testing.assert_allclose(l,r,atol=1e-12,rtol=1e-12)
    eq(dr,-m*(D@r+r@D))
    eq(dx,-m*(D@X+X@D)+q*(D+J))
    eq(dy,-m*(D@Y+Y@D)-q*adj(r)@D@T-b*X@D@adj(r))
    eq(br,2*Z(D,D))
    eq(-tau(f@dx),-2*m*(R(f@D,I)+R(f,D))+A0(f)*A1(I))
    cross=tau(D@Y@g@r)*adj(r)@D@adj(Y)
    eq(cov,(D+J)*Z(D,g)+Y@D@adj(Y)*A1(g)
       +cross+adj(cross)+X@D@X*tau(D@T@g@T))
    for j in range(3):
        P=np.linalg.matrix_power(X,j)
        eq(qxx[j],(D+J)*tau(D@P@X@X)+X@D@X*tau((D+J)@P)
           -(D@X+X@D)*tau(D@X@P))
    print("N",n,"directions",len(dirs),"anisotropic drift, bracket and mixed contractions passed")
from fractions import Fraction as F
assert 2*(F(2,3)-F(8,15))/4==F(1,15)
print("Limiting variance integral is 1/15.")

# Deterministic finite-law check of (2), the non-product correction and
# the speed selected by the limiting refresh measure.
d=np.array([.25,.45,.8])
p=np.array([.4,.3,.3])
m=d@p
def gain(r):
    return d*p+r@d
def flow(r):
    z=gain(r)
    return np.outer(z,z)-2*m*(d[:,None]+d)*r
product=np.outer(p,p)
res=flow(product)
np.testing.assert_allclose(res,np.outer(p*(d-m),p*(d-m)),atol=1e-14)
assert np.linalg.norm(res)>.017
r=np.zeros_like(product)
dt=.25
for j in range(4096):
    a=flow(r)
    b=flow(r+dt*a/2)
    c=flow(r+dt*b/2)
    e=flow(r+dt*c)
    q=d@(p-r.sum(axis=1))
    assert abs(a.sum()-q*q)<1e-14
    update=dt*(a+2*b+2*c+e)/6
    assert update.min()>-1e-14
    r+=update
x=1-r.sum()
q=d@(p-r.sum(axis=1))
rho=gain(r)/gain(r).sum()
bias=1/(rho@(1/d))
print("Product drift norm %.8f, x %.8f, refresh bias %.8f, q/x %.8f" % (np.linalg.norm(res),x,bias,q/x))
assert abs(bias-q/x)<.01
