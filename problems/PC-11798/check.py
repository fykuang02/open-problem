"""Exhaustive small support laws and finite first-order current tests."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
from math import sqrt,pi
import numpy as np

def support(q,depth=5):
    prob={1<<6:F(1)}
    b=q*q
    law={1:F(1,b+1),2:F(1,b+1),3:F(b-1,b+1)}
    for t in range(depth):
        for i in range(t%2,13,2):
            out=defaultdict(F)
            for x,p in prob.items():
                if x & (3<<i):
                    for y,a in law.items(): out[(x&~(3<<i))|(y<<i)]+=p*a
                else: out[x]+=p
            prob=out
        ends=lambda x: ((x&-x).bit_length()-1,x.bit_length()-1)
        norm=defaultdict(F)
        for x,p in prob.items():norm[ends(x)]+=p
        for x,p in prob.items():
            l,r=ends(x)
            if r-l>=2:
                m=r-l-1
                k=x.bit_count()-2
                assert p/norm[l,r]==F((b-1)**k,b**m)
        assert sum(prob.values())==1
    print('q',q,'exact interior check through',depth,'layers')
for q in (2,3):support(q)

def act(G):
    I=np.eye(2)
    basis=[I,np.diag([1,-1]),I[::-1],np.array([[0,-1j],[1j,0]])]
    mat=np.stack([np.kron(a,b) for a,b in product(basis,repeat=2)][1:])
    A=np.einsum('bij,aij->ba',mat.conj(),G.conj().T@mat@G)/4
    Q=np.diag([int(i%4==0) for i in range(1,16)])
    R=.8*Q/3+.2*(np.eye(15)-Q)/12
    J=np.trace(Q@A@R@A.conj().T).real-.2
    X=np.trace(Q@A@Q@A.conj().T).real
    assert abs(J-(X-3*.2)/4)<1e-12
    return J
print('first response identity, swap',act(np.eye(4)),act(np.eye(4)[[0,2,1,3]]))
rng=np.random.default_rng(11798)
for _ in range(30):
    G,_=np.linalg.qr(rng.normal(size=(4,4))+1j*rng.normal(size=(4,4)))
    act(G)

# Verify the normalization of accumulated contacts without a lattice step fit.
w=np.ones(1)
z=0.
for i in range(4096):
    z+=w@w
    w=np.convolve(w,[.2,.8])
ratio=z/sqrt(4096)*sqrt(pi*.64)/2
print('contact sum / leading term',round(ratio,7))
assert abs(ratio-1)<.025
