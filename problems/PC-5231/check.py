"""Finite half-filled matrices and their one-droplet comparison roots."""
from itertools import combinations
import numpy as np
from scipy.linalg import eigvals, eigh
def ring(N,V,gamma):
    L=2*N
    p,q=(1+gamma)/2,(1-gamma)/2
    basis=[sum(1<<x for x in occ) for occ in combinations(range(L),N)]
    ind={v:j for j,v in enumerate(basis)}
    n=len(ind)
    adjacency=np.zeros((n,n))
    for j,v in enumerate(basis):
        for x in range(L):
            y=(x+1)%L
            if (v>>x)&1 and not (v>>y)&1:
                adjacency[ind[v^(1<<x)^(1<<y)],j]=1
    c=adjacency.sum(axis=0)
    assert np.all(c==adjacency.sum(axis=1))
    P=np.flatnonzero(c==1)
    Q=np.flatnonzero(c>1)
    assert len(P)==L
    v=np.zeros(n,bool)
    v[P[0]]=True
    K=adjacency+adjacency.T
    for step in range(1,N+1):
        v=(K@v)>0
        assert np.any(v[P[1:]])==(step==N)
        v[P]=False
    A=V*np.diag(c-1)
    H=A-p*adjacency-q*adjacency.T
    J=np.r_[P[0],Q]
    B=(A-np.sqrt(p*q)*K)[np.ix_(J,J)]
    root=eigh(B,subset_by_index=(0,0),eigvals_only=True)[0]
    e_test=(V-np.sqrt(V**2+8*p*q))/2
    assert root<=e_test+1e-10
    assert V>2-p*q
    spec=eigvals(H)
    real=np.sort(spec.real)
    width=real[L-1]-real[0]
    gap=real[L]-real[L-1]
    alpha=(e_test+min(V-2,0))/2
    r=max(1/V,2/(V-alpha))
    bound=4/(V-alpha)*r**(N-2)/(1-r)
    inside=spec[spec.real<alpha]
    if len(inside):
        assert np.max(abs(inside-root))<=bound+1e-9
    if 2*bound<alpha-e_test:
        assert len(inside)==L
        assert gap>=alpha-root-bound-1e-9
        lb=2*max(p,q)**N/(V+1)**(N-1)/(1+2/(V-2-alpha)**2)
        assert width>=lb-1e-9
    print(N,V,gamma,'%.8f %.8f %.8f %d'%(width,gap,root,len(inside)))
print('N V gamma width gap reference-root roots-left-of-alpha')
for N in (3,5):
    for V in (1.9,2.6,5.,9.):
        ring(N,V,.4)
