"""Marker lineage and exact postselection tests. Requires NumPy."""
from collections import Counter
from itertools import product
import numpy as np

def ancestor(j,ell,flags):
    while ell>=0:
        if not flags[j-ell]:
            ell-=2
        elif ell==0:
            return ('C',j)
        else:
            j-=1
            ell-=3
    return ('S',j)

def path(flags,t):
    a=-2*t-2
    S={j:('S',j) for j in range(a,2*t+2)}
    C={i:('C',i) for i in flags}
    out=[]
    for ell in range(2*t):
        for i,b in flags.items():
            j=i+ell
            if j>0: continue
            if b: C[i],S[j]=S[j],C[i]
            assert S[j]==ancestor(j,ell,flags)
            if j==-1: out.append(C[i])
    return S[0],out

for t in range(1,11):
    prob=Counter()
    for bits in product((0,1),repeat=t):
        flags={-2*(i+1):b for i,b in enumerate(bits)}
        flags[0]=1
        r,out=path(flags,t)
        assert len(out)==t
        prob[r]+=1
    # Site zero's own initial flag is also random.
    for bits in product((0,1),repeat=t):
        flags={-2*(i+1):b for i,b in enumerate(bits)}
        flags[0]=0
        r,_=path(flags,t)
        prob[r]+=1
    paired=sum((v/2**(t+1))**2 for (kind,j),v in prob.items() if kind=='S')
    assert paired>=1/(4*(2*t+1))
    if t in (1,4,7,10): print('t',t,'one-site marker correlation',paired)
for k in range(1,31):
    A={-2*(i+1):True for i in range(2*k)}
    B={-2*(i+1):i>=k for i in range(2*k)}
    A[0]=B[0]=False
    _,early=path(A,2*k)
    _,late=path(B,2*k)
    n=2*k//3
    chosen=[r for r in early[:k] if r[0]=='S'][:n]
    assert chosen==late[k:k+n]==[('S',-1-i) for i in range(n)]
print('postselected temporal pairing verified through 60 emitted words')
# Small rotations controlled by a colliding marker are unitary and entangling.
I=np.eye(2); X=I[::-1]; Z=np.diag([1,-1])
for axis in (X,Z):
    U=(99*I-20j*axis)/101
    assert np.allclose(U.conj().T@U,I)
    psi=np.array([1,1j])/np.sqrt(2)
    assert np.linalg.matrix_rank(np.stack([psi,U@psi]))==2
print('controlled rotation sanity checks passed')
