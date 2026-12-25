"""Finite real-space controls for the pair overlap and noncommuting series."""
import numpy as np
from scipy.linalg import expm
from math import factorial

L, n = 6, 6
D = 2**L
H = np.diag(np.ones(L-1),1)
H = -(H+H.T)/2
K = 0.37*(np.diag(np.ones(L-1),1)-np.diag(np.ones(L-1),-1))
P = np.diag(np.arange(L)>=L//2).astype(float)
V = expm(-2.1j*H)
B = V.conj().T @ P @ V
J = B-P
C = P @ J-J @ P
assert np.allclose(C.conj().T @ C, J@J-(J@J)@(J@J))
assert np.allclose(C@P,(np.eye(L)-P)@C)
assert np.allclose(C@B,(np.eye(L)-B)@C)
cr = []
for i in range(L):
    a = np.zeros((D,D))
    for m in range(D):
        if not m&(1<<i):
            a[m+(1<<i),m] = (-1)**((m% (1<<i)).bit_count())
    cr.append(a)
gen = sum(K[i,j]*cr[i]@cr[j] for i in range(L) for j in range(i+1,L))
psi = expm(gen)[:,0]
psi /= np.linalg.norm(psi)

def lift(A):
    return sum(A[i,j]*(cr[i]@cr[j].T) for i in range(L) for j in range(L))

def mul(A,B):
    return [sum(A[j]@B[k-j] for j in range(k+1)) for k in range(n+1)]

def series(A):
    return [np.linalg.matrix_power(A,k)/factorial(k) for k in range(n+1)]

def evolution(A,D,split):
    if not split:
        return series(A+D)
    half = series(A/2)
    return mul(half, mul(series(D), half))

def logtrace(X):
    assert np.allclose(X[0], np.eye(len(X[0])))
    X[0] = np.zeros_like(X[0])
    Y = X
    total = np.zeros(n+1,complex)
    for k in range(1,n+1):
        total += (-1)**(k-1)*np.trace(Y,axis1=1,axis2=2)/k
        Y = mul(Y,X)
    return total

def check(A,split):
    u = evolution(A,J,split)
    U = evolution(lift(A),lift(J),split)
    direct = logtrace([np.array([[psi.conj()@m@psi]]) for m in U])
    g = np.linalg.solve(np.eye(L)+K.T@K,K.T)
    fold = mul([g@m@K for m in u],[m.T for m in u])
    fold[0] = np.eye(L)
    via_pair = logtrace(fold)/2
    assert np.max(abs(via_pair-direct)) < 1e-11
    return direct.real

for A in (P,np.diag([0.,0.,0.,1.,1.,0.])):
    gap = check(A,False)-check(A,True)
    assert np.max(abs(gap[:3])) < 1e-12
    print("charge sites", int(A.trace()), "difference at orders 3-6", *["%.8f"%x for x in gap[3:]])
    if A.trace()==3:
        assert abs(gap[3]) < 1e-11 and abs(gap[4]) > 1e-6
print("Two-projection identities and paired versus direct Fock coefficients passed.")
