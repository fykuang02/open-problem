"""Rational size check and direct angular momentum test on small spin rings."""
from fractions import Fraction as F
from math import comb
import numpy as np
def log_bounds(q):
    z=(q-1)/(q+1)
    assert 0<=z<=F(1,3)
    v=sum(2*z**(2*j+1)/(2*j+1) for j in range(28))
    return v,v+2*z**57/(57*(1-z*z))
m=11000
lo,hi=log_bounds(F(2))
L=4*m-2
lh=15*hi+log_bounds(F(L,2**15))[1]
upper=(1+lh)/lo
assert (4*m)**25*upper**34<L**34
print('rational upper for 25th power of size bound',float((4*m)**25*upper**34/L**34))
# Compute the local error operator from rest-spin projectors independent of total j.
def spectrum(A):
    v,U=np.linalg.eigh(A)
    twice=np.rint(np.sqrt(np.maximum(0,1+4*v))-1).astype(int)
    for t in sorted(set(twice)):
        B=U[:,twice==t]
        yield t/2,B@B.conj().T
paulis=[np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]
for m in range(2,7):
    S=[[np.kron(np.eye(2**i),np.kron(p/2,np.eye(2**(m-i-1)))) for p in paulis] for i in range(m)]
    J=np.sum(S,axis=0)
    I=np.eye(2**m)
    E=0
    for s in S:
        K=J-s
        for k,P in spectrum(sum(x@x for x in K)):
            E+=P@(.5*I-sum(x@y for x,y in zip(s,K))/(k+1))/m
    M=0
    for j,P in spectrum(sum(x@x for x in J)):
        b=(m-2*j)*(j+1)/(m*(2*j+1))
        M+=P*(b+(1-b)/(2*j+1))
    assert np.linalg.norm(E-M)<1e-11
    print('m, spin trace residual < 1e-11',m)
