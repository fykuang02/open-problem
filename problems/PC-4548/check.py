"""Independent finite checks of the trimer residual and kinetic commutator."""
from collections import defaultdict
from math import sqrt,ceil
import itertools, numpy as np
U,J,W=1.3,.84,1.5
def trimer(n):
    # Coordinates store the two endpoint populations.
    def mul(x):
        val=defaultdict(float)
        for (l,r),c in x.items():
            m=n-l-r
            val[l,r]+=c*(U*(-n*(l+r)+l*l+l*r+r*r)-2*W*l-.6*r)
            if m:
                val[l+1,r]-=c*J*sqrt(m*(l+1))
                val[l,r+1]-=c*J*sqrt(m*(r+1))
            if l: val[l-1,r]-=c*J*sqrt(l*(m+1))
            if r: val[l,r-1]-=c*J*sqrt(r*(m+1))
        return val
    x={(0,0):1.,(1,0):-J/(U*sqrt(n)),(0,1):-J/(U*sqrt(n))}
    for z,c in mul(x).items():
        if sum(z)==2: x[z]=c/(2*U*n)
    y=mul(x)
    for z,c in x.items(): y[z]-=2*J*J/U*c
    return sqrt(n*sum(c*c for c in y.values()))
for n in (50,500,5000,50000):
    err=trimer(n)
    assert err<8
    print("trimer",n,"sqrt(n) times residual","%.8f"%err)
for L in range(3,7):
    X=[x for x in itertools.product(range(L+1),repeat=L) if sum(x)==L]
    D={x:i for i,x in enumerate(X)}
    V=np.array([sum(n*(n-1) for n in x) for x in X])/2
    T=np.zeros((len(X),len(X)))
    for i,x in enumerate(X):
        for a in range(L):
            if not x[a]:continue
            for b in ((a+1)%L,(a-1)%L):
                y=list(x)
                y[a]-=1; y[b]+=1
                T[D[tuple(y)],i]=-sqrt(x[a]*(x[b]+1))
    assert np.allclose(T,T.T)
    assert np.max(np.sum(abs(T),axis=1))<=3*L+1.e-10
    assert abs(np.mean(V)-L*(L-1)/(L+1))<1.e-11
    f=np.minimum(1,np.maximum(0,(2*L-V)/sqrt(L)))
    C=T*(f[:,None]-f[None,:])
    assert np.allclose(C,-C.T)
    label=np.argmax(X,axis=1)
    support=np.where(np.any((label[:,None]!=label[None,:])&(T!=0),axis=0))[0]
    assert all(sorted(X[j])[-1]-sorted(X[j])[-2]<=2 for j in support)
    print("ring",L,"dim",len(X),"moving-label columns",len(support))
print("Finite algebra checks passed.")
