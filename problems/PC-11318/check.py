"""Finite tracial trace identities and postselection bound."""
from functools import reduce
import numpy as np

n,m=6,4
D,M=2**n,2**m
K=D//M
I,X,Y,Z=(np.eye(2),np.array([[0,1],[1,0]]),
         np.array([[0,-1j],[1j,0]]),np.diag([1,-1]))
pauli=[[reduce(np.kron,[p if j==i else I for j in range(n)])
        for p in (X,Y,Z)] for i in range(n)]
H=sum(pauli[i][2]@pauli[(i+1)%n][2]+.9*pauli[i][2]+1.1*pauli[i][0]
      for i in range(n))
e,v=np.linalg.eigh(H)
U=(v*np.exp(-.47j*e))@v.T
conj=U.conj().T
def sq(a):return np.vdot(a,a).real/D
def ent(p):
    p=p[p>0]
    return -p@np.log(p)
def f(x):
    z=min(.5,x)
    return ent(np.array([z,1-z]))
A=U.T.reshape(D,M,K)
states=A@A.conj().transpose(0,2,1)
S=np.array([ent(np.linalg.eigvalsh(r)) for r in states])
p=.25
ev=np.argsort(S)[-int(p*D):]
err=[]
pair=0.
for i in range(m):
    bit=(np.arange(D)>>(n-1-i))&1
    failure=np.ones(D)
    leakage=0.
    for a in range(2):
        B=U[:,bit==a]@U[:,bit==a].conj().T
        E=B.reshape(M,K,M,K).trace(axis1=1,axis2=3)/K
        failure[bit==a]-=np.trace(states[bit==a]@E,axis1=1,axis2=2).real
        leakage+=sq(B-np.kron(E,np.eye(K)))
    assert abs(failure.mean()-leakage)<1.e-11
    assert failure[ev].mean()<=leakage/p+1.e-11
    err.append(leakage)
    for j in range(m,n):
        for q in pauli[j]:
            z=conj@q@U
            pair+=sum(sq(P@z-z@P) for P in pauli[i])
assert sum(err)<=pair/8+1.e-11
for prob,ix in [(1,np.arange(D)),(p,ev)]:
    bound=-np.log(prob)+sum(f(a/prob) for a in err)
    assert S[ix].mean()<=bound+1.e-11
    print(f"p={prob:.2f} mean entropy={S[ix].mean():.8f} bound={bound:.8f}")
print(f"decoder error sum={sum(err):.8f} pair bound={pair/8:.8f}")
for length in range(1,40):
    for r in range(length):
        for dist in range(1,2*length):
            assert sum(i+dist>=length for i in range(r,length-r))<=max(0,dist-r)
print("line pair counts passed")
