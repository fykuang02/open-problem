"""Finite periodic matrices and rational optimization inequalities."""
import os
for key in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
from fractions import Fraction as F
from math import sqrt
import numpy as np

def crossz(x,y):
    return (x[0]@y[1]+y[1]@x[0]-x[1]@y[0]-y[0]@x[1])/2

def test(n,u):
    d=2**n
    op=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])/2
    S=np.array([[np.kron(np.kron(np.eye(2**i),p),np.eye(2**(n-i-1))) for p in op] for i in range(n)])
    J=np.roll(S,-1,axis=1)@np.roll(np.roll(S,1,axis=1),-1,axis=0)-np.roll(S,1,axis=1)@np.roll(np.roll(S,-1,axis=1),-1,axis=0)
    H=np.sum(S@np.roll(S,-1,axis=0),axis=(0,1))
    eig,V=np.linalg.eigh(H)
    om=eig[:,None]-eig[None,:]
    def U(X,t):return V@((V.conj().T@X@V)*np.exp(1j*t*om))@V.conj().T
    def B(X,t):return V@((V.conj().T@X@V)*(t*np.sinc(om*t/(2*np.pi))*np.exp(.5j*t*om)))@V.conj().T
    M=sum(sum(S[1:b+1]) for b in range(1,u+1))/u
    def angle(t):return crossz(U(M,t),M)
    Cj=np.mean(J[1:u+1],axis=0)
    err=[]
    for s in [0.125,1.,3.75]:
        B0=B(J[0],s)
        C=B(Cj,s)
        D=B0-C
        K=crossz(U(B0,s),B0)
        E=crossz(U(C,s),B0)+crossz(U(D,s),C)
        err.append(np.linalg.norm(D-U(M,s)+M)/sqrt(d))
        err.append(np.linalg.norm(K-E-angle(s)-U(angle(s),s)+angle(2*s))/sqrt(d))
    assert max(err)<1.e-11
    print(f'N={n} u={u}: {len(err)} checks, max residual {max(err):.3e}')

def exponents():
    for nu in [F(654,1000),F(655,1000),F(65568,100000),F(655686,1000000)]:
        blo=1/(6-8*nu)
        bhi=3*(1-nu)/(nu*(F(5,2)-2*nu))
        beta=(blo+bhi)/2
        alo=beta*nu/(3*(1-nu))
        ahi=(1-beta*nu)/(nu-F(1,2))
        alpha=(alo+ahi)/2
        assert 0<alo<alpha<ahi<1
        assert beta*nu-1+alpha*(nu-F(1,2))<0
        assert beta*nu/2-alpha*3*(1-nu)/2<0
        assert F(1,6)+beta*(4*nu/3-1)<0
    print(f'Four exact rational tests passed; threshold {(89-sqrt(433))/104:.12f}')
if __name__=='__main__':
    assert __debug__
    for n,u in [(5,1),(5,3),(6,4),(7,5)]:
        test(n,u)
    exponents()
