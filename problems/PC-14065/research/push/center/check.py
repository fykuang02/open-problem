"""Test the exact endpoint and area identity on a finite periodic XXX chain."""
import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from numpy.polynomial.legendre import leggauss
def crossz(A,B):
    return (A[0]@B[1]+B[1]@A[0]-A[1]@B[0]-B[0]@A[1])/2
def test(n):
    d=2**n
    op=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])/2
    S=np.array([[np.kron(np.kron(np.eye(2**i),p),np.eye(2**(n-i-1))) for p in op] for i in range(n)])
    J=np.roll(S,-1,axis=1)@np.roll(np.roll(S,1,axis=1),-1,axis=0)-np.roll(S,1,axis=1)@np.roll(np.roll(S,-1,axis=1),-1,axis=0)
    H=np.sum(S@np.roll(S,-1,axis=0),axis=(0,1))
    E,V=np.linalg.eigh(H)
    om=E[:,None]-E[None,:]
    def U(X,t):return V@((V.conj().T@X@V)*np.exp(1j*t*om))@V.conj().T
    def B(X,t):return V@((V.conj().T@X@V)*(t*np.sinc(om*t/(2*np.pi))*np.exp(.5j*t*om)))@V.conj().T
    nodes,weights=leggauss(36)
    def area(a,t):
        v=t*(nodes+1)/2
        contact=B(S[a,2]+S[(a+1)%n,2],t)/2
        return contact+sum(c*crossz(U(J[a],u),B(J[a],u)) for u,c in zip(v,t*weights/2))
    errs=[]
    for t in (.125,1.25,3.75):
        for b in (1,2,n-1):
            P=sum(S[1:b+1])
            Q=sum((crossz(S[i],S[j]) for i in range(1,b+1) for j in range(i+1,b+1)),np.zeros_like(H))
            lhs=U(Q,t)-Q
            rhs=crossz(B(J[0]+J[b],t),(P+U(P,t))/2)+area(0,t)-area(b,t)
            errs.append(np.linalg.norm(lhs-rhs)/np.sqrt(d))
    assert max(errs)<1e-11
    print(f'N={n}, {len(errs)} interval/time tests, max residual {max(errs):.3e}')
if __name__=='__main__':
    for n in (4,5,6):
        test(n)
