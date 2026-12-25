"""Open-chain test of the two strings, transfers and coupling sign symmetry."""
import numpy as np
from scipy.linalg import eigh

N = 4
t = 1.046
z1, z2 = 1.126, -0.743
size = 4**N
state = np.arange(size)
occ = (state[:, None] >> np.arange(2*N)) & 1
up = occ[:, ::2]
down = occ[:, 1::2]
s = (up-down)/2
eta = (up+down-1)/2
v = ((up-.5)*(down-.5)).sum(axis=1)
flags = (up != down)
a = (flags @ (2**np.arange(N))).astype(int)


def hop(norb, stride):
    # Build the hopping in an ordered basis including the fermionic sign.
    H = np.zeros((2**norb,)*2)
    for i in range(2**norb):
        for x in range(norb-stride):
            y = x+stride
            if ((i >> x) ^ (i >> y)) & 1:
                parity = sum((i >> k) & 1 for k in range(x+1,y))
                H[i ^ (1<<x) ^ (1<<y), i] -= (-1)**parity
    return H


def probs(H):
    d, c = eigh(H)
    return np.abs((c * np.exp(-1j*t*d)) @ c.T)**2


def check(diff, tol=2e-11):
    assert np.max(np.abs(diff)) < tol


H = hop(2*N, 2)
Hr = H*(v[:,None] == v)
Pf = probs(hop(N, 1))
P = probs(Hr)
strings = [(tuple(si[fi]), tuple(ei[~fi])) for si, ei, fi in zip(s, eta, flags)]
same = np.array([[i == j for i in strings] for j in strings])
check(P - Pf[a[:,None], a]*same)
bits = (np.arange(2**N)[:, None] >> np.arange(N)) & 1
for q in [s,eta]:
    C = 8*q.T @ P @ q/size
    for j in range(N):
        for i in range(N):
            diff = bits[:, :j+1].sum(1)[:,None]-bits[:, :i+1].sum(1)
            f = 2*np.sum(Pf*(diff == 0)*bits[:,j,None]*bits[:,i])/2**N
            check(C[j,i]-f)
for cut in range(1,N):
    Q = (z1*s+z2*eta)[:, :cut].sum(1)
    u = np.exp(1j*Q)
    cf = (u.conj() @ P @ u)/size
    counts = bits[:, :cut].sum(1)
    n = np.abs(counts[:,None]-counts)
    check(cf-np.sum(Pf*(np.cos(z1/2)*np.cos(z2/2))**n)/2**N)
print("All rank profiles, ordered strings and joint transfer tests passed.")
for U in [4,8,16,32,64]:
    plus = probs(H+np.diag(U*v))
    minus = probs(H-np.diag(U*v))
    check(plus-minus)
    # A bounded finite-system illustration only. The coefficient can oscillate.
    diff = np.abs(s.T @ (plus-P) @ s).max()*8/size
    print(f"U = {U:2d}    U^2 times maximum spin profile difference = {diff*U**2:.6f}")
print("Sign symmetry passed.")
