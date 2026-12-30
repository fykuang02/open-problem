"""Toy tests of the frame argument and the global eigenvector identity."""
from itertools import combinations_with_replacement, product
import numpy as np

# A 3 by 3 tile with one field spin per side. Enumerate all assignments.
length=3
points=list(product(range(length),repeat=2))
bits={p:1<<i for i,p in enumerate(points)}
full=(1<<len(points))-1
fields=sum(bits[p] for p in [(0,1),(2,1),(1,0),(1,2)])
edges=[(bits[x],bits[y]) for x,y in product(points,repeat=2)
       if abs(x[0]-y[0])+abs(x[1]-y[1])==1]
def event(s):
    for b in bits.values():
        if not (b & fields & s):continue
        cluster=b
        while True:
            prev=cluster
            for x,y in edges:
                if x&cluster and y&s:cluster|=y
            if prev==cluster:break
        if (cluster&fields).bit_count()>1:return False
    return True
D=[event(s) for s in range(full+1)]
def submasks(m):
    k=m
    while True:
        yield k
        if not k:break
        k=(k-1)&m
rect=split=checked=0
pairs=list(combinations_with_replacement(range(length),2))
for (a,b),(c,d) in product(pairs,repeat=2):
    rect+=1
    tile=[(x,y) for x,y in points if a<=x<=b and c<=y<=d]
    Y=sum(bits[p] for p in tile)
    J=sum(bits[x,y] for x,y in tile if x in (a,b) or y in (c,d))
    for exterior in submasks(full^Y):
        if len({D[exterior|t] for t in submasks(Y)})!=2:continue
        split+=1
        for inside in submasks(Y^J):
            s=inside|exterior
            assert D[s] and not D[s|J]
            for h in bits.values():
                if h&J:
                    if not D[s|h]:break
                    s|=h
            assert D[s] and not D[s|h] and h&J
            checked+=1
print('rectangle count',rect,'split exteriors',split,'frame paths',checked)

# Matched-sector probabilities on two bits, with a full doubled space.
rng=np.random.default_rng(12926)
w=np.array([.11,.23,.39,.27])
psi=np.zeros(16,complex)
psi[::5]=np.sqrt(w)
Q=np.eye(16)-np.outer(psi,psi.conj())
B=rng.normal(size=(16,16))+1j*rng.normal(size=(16,16))
H=Q@(np.eye(16)+B.conj().T@B)@Q
K=H-3*np.eye(16)
A=np.kron(np.array([[0,1],[1,0]]),np.eye(8))
parts=[A,K-A]
assert min(np.linalg.norm(z@psi) for z in parts)>0.5
for mask in range(1,15):
    P=np.diag([int(bool(mask&(1<<(i//4)))) for i in range(16)])
    p=(psi.conj()@P@psi).real
    u=(P@psi-p*psi)/np.sqrt(p*(1-p))
    cross=sum((P@psi).conj()@A@(psi-P@psi) for A in parts)
    assert abs(p*(1-p)*(u.conj()@H@u)+cross)<1e-10
print('14 nonempty proper cuts, global residual below 1e-10')
