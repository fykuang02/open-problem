"""Checks of the ten-pulse case split and the local spin identities."""
from itertools import product
import numpy as np
from math import sqrt
counts=[]
for a,b,c,d,e in product(range(11),repeat=5):
    if a+b+c+d+e!=10 or b<2 or d<2 or c<3 or e<1:continue
    if e==1 and a<2:continue
    if a==0 and c<=3 and d<=2:continue
    counts.append((a,b,c,d,e))
assert counts==[(0,2,3,3,2),(0,2,4,2,2),(1,2,3,2,2),(2,2,3,2,1)]
print("Survivors after the prior count bounds",counts)
X=np.array([[0,1],[1,0]],complex)
Y=np.array([[0,-1j],[1j,0]])
Z=np.diag([1.,-1.])
P=[X,Y,Z]
def op(A,j,n):
    return np.kron(np.kron(np.eye(1<<j),A),np.eye(1<<(n-j-1)))
s=np.array([0,1,-1,0])/sqrt(2)
U=np.kron(s[:,None],np.eye(2))
# Physical order 456, then pair 45 is the defining pair.
V=np.zeros((8,2))
V[[1,2,4],0]=np.array([2,-1,-1])/sqrt(6)
V[[3,5,6],1]=np.array([1,1,-2])/sqrt(6)
R=np.hstack((U,V))
S=np.kron(np.eye(2),s[:,None])
Q=R.T@S@S.T@R
assert np.allclose(np.diag(Q),[.25,.25,.75,.75])
assert np.allclose(Q@np.kron(X,np.eye(2))@Q,np.trace(Q@np.kron(X,np.eye(2)))*Q/2)
assert np.isclose(abs(np.trace(Q@np.kron(X,np.eye(2)))/2),sqrt(3)/2)
for p in P:
    assert np.allclose(R.T@op(p,2,3)@R,np.kron(np.diag([1,-1/3]),p))
for a in [0,.5,.8,1]:
    W=a*U+np.sqrt(1-a*a)*np.exp(.39j)*V
    PWs=[op(p,2,3)@W for p in P]
    for T,p in zip(PWs,P):
        assert np.allclose(W.conj().T@T,(4*a*a-1)*p/3)
    assert np.linalg.matrix_rank(np.hstack([W]+PWs))==(6 if a==0 else 2 if a==1 else 8)
triplet=np.eye(4)-np.outer(s,s)
assert np.allclose(np.stack([op(p,0,2)@s for p in P])@np.stack([op(p,0,2)@s for p in P]).conj().T,np.eye(3))
T=V.reshape(2,2,2,2).transpose(2,1,0,3).reshape(8,2)
assert np.allclose(np.kron(np.eye(2),triplet)@T,T)
assert np.linalg.norm(np.kron(np.eye(2),triplet)@sum(op(p,0,3)@op(p,1,3) for p in P)@T)>1
assert np.linalg.norm(np.kron(np.eye(2),np.outer(s,s))@sum(op(p,0,3)@op(p,1,3) for p in P)@T)>1
print("Polarization, recoupling, triplet transitions and Pauli span checks passed.")
def perm(word):
    a=list(range(1,7))
    for i in word:
        a[i-1],a[i]=a[i],a[i-1]
    return a
assert perm([1,2,3,4,5,4,3,2,1])==[6,2,3,4,5,1]
assert perm([1,2,3,4,5,3,4,3,2,1])==[6,2,3,5,4,1]
print("Full-swap ladder and conjugated extra central exchange checked.")
