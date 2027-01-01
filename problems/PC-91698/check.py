"""Projected Clifford paths and one-cell rank checks."""
from itertools import product
import numpy as np

def d(p):
    # Bits X_left, Z_left, X_right, Z_right
    a,b,c,e=[(p>>j)&1 for j in range(4)]
    return e | ((c^b)<<1) | (b<<2) | ((a^e)<<3)

A={1,2,3}
B={4,8,12}
E={p for p in range(16) if d(p) in B}
F={p for p in range(16) if d(p) in A}
assert not E&B and not F&A and len(E)==len(F)==3
assert len({d(p) for p in range(16)})==16

def step(P):
    v=[0]+list(map(d,P))+[0]
    return tuple(((q&3)<<2) | (p>>2) for p,q in zip(v,v[1:]))

for L in range(2,6):
    for X,Y,direction in [(E,A,1),(B,F,0)]:
        longest=total=0
        for left,right in product(X,Y):
            for middle in product(range(16),repeat=L-2):
                v=(left,*middle,right)
                total+=1
                for t in range(1,4*L+11):
                    out=step(v)
                    assert not out[0 if direction else -1]
                    v=out[direction:direction+L]
                    if v[0] not in X or v[-1] not in Y:
                        longest=max(longest,t)
                        break
                else:
                    raise AssertionError("escaped too late")
        print("cell span, drift, columns, first zero power",L,direction,total,longest)

I=np.eye(2)
X=np.array([[0,1],[1,0]])
Y=np.array([[0,-1j],[1j,0]])
Z=np.diag([1,-1])
p=[X,Y,Z]
V=np.eye(4)
for P,x in zip(p,(.08,.17,.31)):
    V=V@(np.cos(x)*np.eye(4)+1j*np.sin(x)*np.kron(P,P))
loc=[np.kron(P,I) for P in p]+[np.kron(I,P) for P in p]
cross=[np.kron(P,Q) for P in p for Q in p]
U=np.array([[np.trace(C@V@L@V.conj().T).real/4 for L in loc] for C in cross])
sv=np.linalg.svd(U,compute_uv=False)
assert min(sv)>.1
print("one-cell projected singular values",sv.round(6))
