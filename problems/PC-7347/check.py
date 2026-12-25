"""Independent small-ring highest-weight test using individual spin matrices."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
from math import sqrt,comb
import numpy as np

def mult(L,S):
    k=round(L/2-S)
    return (comb(L,k) if k>=0 else 0)-(comb(L,k-1) if k>=1 else 0)

def basis(L,S):
    st=[k for k in range(1<<L) if k.bit_count()==round(L/2+S)]
    up={k:i for i,k in enumerate(k for k in range(1<<L)
                                if k.bit_count()==round(L/2+S)+1)}
    d=len(st)
    idx={k:i for i,k in enumerate(st)}
    jplus=np.zeros((len(up),d))
    T=np.zeros((d,d))
    H=np.zeros_like(T)
    for i,k in enumerate(st):
        T[idx[(k>>1)+((k&1)<<(L-1))],i]=1
        for site in range(L):
            if not k>>site&1:
                jplus[up[k+(1<<site)],i]=1
            for distance,factor in [(1,-1.),(2,-3.)]:
                other=(site+distance)%L
                swap=k^((1<<site)+(1<<other)) if ((k>>site)^(k>>other))&1 else k
                H[idx[swap],i]+=.5*factor
                H[i,i]-=.25*factor
    val,V=np.linalg.eigh(jplus.T@jplus)
    P=V[:,val<1.e-8]
    assert P.shape[1]==mult(L,S)
    # A Hermitian combination resolves energy and momentum.
    G=H+.12345*(T+T.T)+.98233j*(T-T.T)
    _,R=np.linalg.eigh(P.T@G@P)
    Q=P@R
    for A in (H,T):
        assert np.allclose(A@Q,Q*np.diag(Q.conj().T@A@Q),atol=1.e-9)
    return st,Q

def run(L):
    sectors={S:basis(L,S) for S in np.arange((L%2)/2,L/2+1)}
    count=0
    for S,(st,V) in sectors.items():
        if S==0 or S==L/2:
            continue
        z=np.array([(k&1)-.5 for k in st])
        R=(V.conj().T@(V*z[:,None]))*sqrt((S+1)/S)
        lam=sqrt(S*(S+1))/L
        assert np.allclose(np.diag(R),lam)
        X=R-lam*np.eye(len(R))
        p=S*(L+2*S+2)/(L*(2*S+1))
        u=.25+.5/L-lam**2
        assert np.allclose((abs(X)**2).sum(axis=0),u)
        assert abs(np.trace(np.linalg.matrix_power(X,4))/len(R)-u*u*(1/(p*(1-p))-3))<1.e-9
        st2,W=sectors[S+1]
        pair={k:i for i,k in enumerate(st2)}
        O=np.zeros((len(st2),len(st)))
        for j,k in enumerate(st):
            if not k&1:O[pair[k+1],j]=-1/sqrt(2)
        B=W.conj().T@O@V
        expected=.25-S/(2*L)
        assert np.allclose((abs(B)**2).sum(axis=0),expected)
        gram=B.conj().T@B
        assert np.linalg.matrix_rank(B,tol=1.e-8)==mult(L-1,S+.5)
        assert np.allclose(gram@gram,gram*(2*S+1)/(4*S+4))
        sym=expected*sqrt((2*S+3)*mult(L,S)/((2*S+1)*mult(L,S+1)))
        assert abs(sym-sqrt((L-2*S)*(L+2*S+4))/(4*L))<1.e-10
        count+=1
    print('L',L,'positive nonsaturated source spins checked',count)
for L in (6,7,8,9,10):
    run(L)
print('All local-spin diagonal, off-diagonal and block moment tests passed.')
