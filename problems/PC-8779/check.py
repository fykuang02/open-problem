"""Finite algebra checks. No fitted transport or mixing assumption."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from math import pi,sqrt

L=7
D=2**L
z=np.array([[1-2*((k>>j)&1) for j in range(L)] for k in range(D)])
H=np.diag((z*np.roll(z,1,axis=1)+.37*z).sum(axis=1))
P=np.zeros_like(H)
j=np.arange(D)
for i in range(L):
    H[j^(1<<i),j]+=1.08
P[(j>>1)+((j&1)<<(L-1)),j]=1
# Resolve energy and translation with a commuting Hermitian combination.
_,V=np.linalg.eigh(H+.134*P+.134*P.T+.391j*(P-P.T))
E=np.real(np.diag(V.conj().T@H@V))
momentum=np.diag(V.conj().T@P@V)
assert np.allclose(H@V,V*E,atol=1.e-10)
assert np.allclose(P@V,V*momentum,atol=1.e-10)
O=V.conj().T@(z[:,0,None]*V)
O2=V.conj().T@(z[:,1,None]*V)
assert np.allclose(abs(O),abs(O2),atol=1.e-10)
X,W=np.polynomial.legendre.leggauss(65)
shell=np.argsort(abs(E))[:D//4]
for t,omega in ((1.,0.),(2.,.7),(5.,.25)):
    q=E[:,None]-E[None,:]-omega
    K=(t/(2*pi))*np.sinc(t*q/(2*pi))**2
    # Integrate Heisenberg matrix elements rather than inserting the sinc filter.
    A=np.zeros_like(O)
    for x,w in zip(X,W):
        time=t*(1+x)/2
        u=np.exp(1j*time*E)
        A+=t*w/2*np.exp(-1j*omega*time)*(u[:,None]*O*u.conj()[None,:])
    B=A.conj().T@A/(2*pi*t)
    assert np.linalg.eigvalsh(B)[-1]<=t/(2*pi)+1.e-10
    assert np.allclose(np.diag(B),(abs(O)**2*K).sum(axis=0),atol=1.e-10)
    sub=np.copy(K)
    np.fill_diagonal(sub,0.)
    weight=sub[:,shell]
    density=weight.sum()/len(shell)
    variance=np.sum(weight*abs(O[:,shell])**2)/weight.sum()
    expected=np.real(np.diag(B)[shell]).mean()-K[0,0]*np.mean(abs(np.diag(O)[shell])**2)
    assert abs(density*variance-expected)<1.e-10
    print(f'T={t:g} frequency={omega:g} density times pair mean={density*variance:.8f}')
print('Translation identities, positive kernels, diagonal subtraction and shell weights verified.')

# Disjoint Hermitian observables in a translation eigenbasis.
# Full-space trace of exp(sum of three disjoint projectors) factors exactly.
for lam in (-1.,.7,2.):
    X=((1+z[:,:3])/2).sum(axis=1)
    eig=np.real(np.diag(V.conj().T@(X[:,None]*V)))
    assert np.allclose(eig,3*(1+np.diag(O).real)/2)
    assert np.exp(lam*eig).mean()<=np.exp(lam*X).mean()+1.e-10
    assert np.allclose(np.exp(lam*X).mean(),((1+np.exp(lam))/2)**3)
print('Disjoint-translate exponential trace test passed.')
