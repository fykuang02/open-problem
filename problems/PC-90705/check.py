"""Finite XXX chain tests, with no fit to the entropy exponent."""
from itertools import combinations
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from scipy.special import rel_entr

for L in [8,10,12,14,16]:
    ix=np.array([sum(1<<i for i in t) for t in combinations(range(L),L//2)])
    d=len(ix)
    row={s:i for i,s in enumerate(ix)}
    z=((ix[:,None]>>np.arange(L))&1)-.5
    rr=[]; cc=[]
    for i,v in enumerate(ix):
        for j in range(L):
            k=(j+1)%L
            if z[i,j]!=z[i,k]:
                rr.append(i); cc.append(row[v^(1<<j)^(1<<k)])
    H=coo_matrix((np.full(len(rr),-.5),(rr,cc)),shape=(d,d)).tocsr()
    H.setdiag((z*np.roll(z,1,axis=1)).sum(1))
    w,V=eigsh(H,k=1,which='SA',v0=np.ones(d))
    psi=V[:,0]
    prob=psi**2
    if L<=10:
        # Vertical spins +/- 1. Auxiliary horizontal current also +/- 1.
        # Conservation fixes it after every vertex once the left seam is chosen.
        T=np.zeros((d,d))
        for i,r in enumerate(z):
            delta=np.cumsum(r-z,axis=1)
            valid=sum(np.all(abs(s+delta)==.5,axis=1) for s in [-.5,.5])
            T[i,:]=valid*2.**np.sum(r!=z,axis=1)
        np.testing.assert_allclose(T,T.T)
        v=np.linalg.eigh(T)[1][:,-1]
        np.testing.assert_allclose(prob,v**2,atol=1e-12)
    Y=np.array([z[:,(2*i+np.arange(-1,3))%L]@np.array([1,3,3,1])/4
                for i in range(L//2)])
    a=-(Y*prob)@Y[0]
    assert max(a[0],-min(a[2:-1]))<1e-11
    var=(np.cumsum(Y,axis=0)**2)@prob
    # Finite periodic row sum equals zero. Include all winding images once.
    for n in range(1,L//2+1):
        assert abs(a.sum())<1e-11
        np.testing.assert_allclose(var[n-1],-n*a[0]-2*sum((n-k)*a[k] for k in range(1,n)),atol=1e-10)
    # Pick disjoint four-site cells at distance two in the cell convention.
    x,y=Y[0],-Y[2]
    X,xi=np.unique(x,return_inverse=True)
    B,yi=np.unique(y,return_inverse=True)
    P=np.zeros((len(X),len(B)))
    np.add.at(P,(xi,yi),prob)
    Q=np.outer(P.sum(axis=1),P.sum(axis=0))
    I=rel_entr(P,Q).sum()
    cost=.2*np.outer(X,np.clip(B,-.5,.5))
    bound=(cost*P).sum()-np.log((np.exp(cost)*Q).sum())
    assert I>=bound-1e-12
    M=np.zeros((2**(L//2),2**(L//2)))
    M[ix%(2**(L//2)),ix>>(L//2)]=psi
    p=np.linalg.svd(M,compute_uv=False)**2
    S=-rel_entr(p,1.).sum()
    assert I<2*S
    print("L, V(2), -<Y0Y2>, tilt, MI, half entropy", L,
          *(f"{v:.7f}" for v in (var[1],a[2],bound,I,S)))
