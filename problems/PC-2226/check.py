"""Exact defect census and first-order compression of a dressed qutrit model."""
from itertools import product
import numpy as np

for L in (4,5,6,7,8):
    E=[]
    for s in product(range(3),repeat=L):
        count=(s.count(1),s.count(2),
               sum(s[j]==s[j-1]==1 for j in range(L)))
        if count==(1,0,0):
            E.append(s)
    assert len(E)==L
    # A translation-invariant physical exchange on the 0,1 labels.
    # The product of exp(i*theta*X_j X_{j+1}) dresses this perturbation.
    # No label 2 can appear in this matrix element, so restrict to binary.
    n=2**L
    x=np.arange(n)
    W=np.zeros((n,L),complex)
    W[2**np.arange(L),np.arange(L)]=1
    theta=.27
    masks=[(1<<j)|(1<<((j+1)%L)) for j in range(L)]
    for mask in masks:
        W=np.cos(theta)*W+1j*np.sin(theta)*W[x^mask]
    V=np.zeros_like(W)
    for j,mask in enumerate(masks):
        ix=x[((x>>j)^(x>>((j+1)%L)))&1==1]
        V[ix]+=W[ix^mask]
    T=W.conj().T@V
    assert np.linalg.norm(T-T.T.conj())<1e-12
    assert abs(T[0,1])>.01
    R=np.roll(np.eye(L),1,axis=0)
    assert np.linalg.norm(R@T-T@R)<1e-12
    ev=np.linalg.eigvalsh(T)
    print("L",L,"multiplicity",len(E),"hopping %.8f width %.8f" %
          (abs(T[0,1]),np.ptp(ev)))
print("Finite compression only.")
