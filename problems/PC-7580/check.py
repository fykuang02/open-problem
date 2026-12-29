"""Small rings, finite unitaries, and a square-root renewal example."""
from functools import reduce
import numpy as np

n=4
d=2**n
I,X,Y,Z=(np.eye(2),np.array([[0,1],[1,0]]),
         np.array([[0,-1j],[1j,0]]),np.diag([1,-1]))
def term(i,P,Q=I):
    a=[I]*n
    a[i],a[(i+1)%n]=P,Q
    return reduce(np.kron,a)

h=np.array([term(i,Z,Z)+.9*term(i,Z)+1.1*term(i,X) for i in range(n)])
chi=np.trace(h[0]@h[0]).real/d
assert abs(chi-3.02)<1e-12
a=np.array([[term(i,P,Q) for P in (X,Y,Z) for Q in (I,X,Y,Z)] for i in range(n)])
e,V=np.linalg.eigh(h.sum(axis=0))
U=(V*np.exp(1j*e))@V.conj().T
b=U@a[0]@U.conj().T
C=np.einsum("naij,bji->nab",a,b)/d
u=(C.real**2).sum()/12
c=np.trace(h@(U@h[0]@U.conj().T),axis1=1,axis2=2).real/(d*chi)
assert abs(c.sum()-1)<1e-12 and u>=(c@c)/12-1e-12
def v(batch):
    return sum(np.kron(P,P) for P in batch)/np.sqrt(12)
swap=sum(np.vdot(v(arr),v(b)).real/d**2 for arr in a)
assert abs(u-swap)<1e-12
print(f"ring n={n} susceptibility={chi:.6f} u1={u:.9f} four-leg={swap:.9f}")

rng=np.random.default_rng(7580)
U=np.linalg.qr(rng.normal(size=(12,12))+1j*rng.normal(size=(12,12)))[0]
P=np.eye(12)[:,:3]
Q=np.eye(12)-P@P.T
K=[None]
G=[np.eye(3)]
for t in range(1,21):
    K.append(P.T@U@np.linalg.matrix_power(Q@U,t-1)@P)
    G.append(P.T@np.linalg.matrix_power(U,t)@P)
    assert np.linalg.norm(G[t]-sum(G[t-j]@K[j] for j in range(1,t+1)))<1e-12
for r in (.01,.5,.9,.99,.999):
    A=P.T@np.linalg.inv(np.eye(12)-r*U)@P
    b=(2*A[0,0].real-1)/(1-r*r)
    assert max(np.linalg.norm(A[:,0]),np.linalg.norm(A[0]))**2<=b+1e-11
print("20 matrix renewals and five resolvent checks passed")

# G(r)=(1-r)^(-1/2), K(r)=1-(1-r)^(1/2), A=1/sqrt(pi).
u=1.
for t in range(1,50001):
    u*=(2*t-1)/(2*t)
k=u/(2*t-1)
limit=1/(2*np.sqrt(np.pi))
assert abs(t**1.5*k-limit)<5.e-6
print(f"scalar n={t} n^(3/2) K_n={t**1.5*k:.9f} limit={limit:.9f}")
