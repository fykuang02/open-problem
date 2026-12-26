"""Numerical column test on a chain of two interacting dimers and a single spin."""
import numpy as np
from itertools import product

rng=np.random.default_rng(6969)
I=np.eye(2)
X=np.array([[0,1],[1,0]])
Y=np.array([[0,-1j],[1j,0]])
Z=np.diag([1,-1])
def kron(a):
    out=np.ones((1,1))
    for b in a:
        out=np.kron(out,b)
    return out

# Two dimers and a spin, with fully random dimer eigenvectors.
D=[4,4,2]
U=[]
E=[]
for d in D:
    U.append(np.linalg.qr(rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)))[0])
    E.append(rng.uniform(-1,1,size=d))
V=kron(U)
e=np.array([sum(x) for x in product(*E)])
A=np.array([V.conj().T@kron([I]*i+[a]+[I]*(4-i))@V for i in range(5) for a in (X,Y,Z)])
g=e[None,:]-e[:,None]
mask=~np.eye(len(e),dtype=bool)
rate=np.ones_like(g)
rate[mask]=g[mask]/(-np.expm1(-g[mask]))*np.exp(-abs(g[mask]))
W=np.sum(abs(A)**2,axis=0)*rate
np.fill_diagonal(W,0.)
R=W.sum(axis=0)
groups={}
for u,v in zip(*np.nonzero(mask)):
    groups.setdefault(round(float(e[u]-e[v]),10),[]).append((u,v))
assert max(map(len,groups.values()))==16
count=0
for block in groups.values():
    for u,v in block:
        off=bound=0.
        for i,j in block:
            if u==i: continue
            off+=abs(np.vdot(A[:,j,v],A[:,i,u]))*rate[i,u]
            bound+=(W[i,u]+W[j,v])/2
        escape=(R[u]+R[v])/2-bound
        assert off<=bound+1e-10 and escape>=-1e-10
        count+=1
print("block count",len(groups),"max multiplicity",max(map(len,groups.values())))
print("column inequalities",count)
# Direct rank-escape test using all disjoint group sizes up to five.
for s in range(2,6):
    u=V[:,0]
    M=[]
    z=np.argmax((abs(u.reshape(2**s,-1))**2).sum(axis=1))
    for i in range(s):
        x=(z>>(s-1-i))&1
        M.append(kron([I]*i+[I[:,[1-x]]@I[[x],:]]+[I]*(4-i))@u)
    p=np.max((abs(u.reshape(2**s,-1))**2).sum(axis=1))
    assert np.linalg.svd(np.stack(M),compute_uv=False)[-1]**2>=p-1e-12
print("one-flip Gram bounds passed")
