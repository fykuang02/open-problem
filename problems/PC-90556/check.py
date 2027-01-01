"""Exact commutation and flux-incidence checks on the specified tori."""
from itertools import combinations
def verify(L):
    def a(i,j):
        return 2*(i%L+L*(j%L))
    def b(i,j):
        return a(i,j)+1
    bonds = {}
    faces = []
    for i in range(L):
        for j in range(L):
            for c,v in enumerate((b(i-1,j),b(i,j-1),b(i,j))):
                bonds[a(i,j),v] = c
            faces.append([a(i,j),b(i,j),a(i+1,j),b(i+1,j-1),a(i+1,j-1),b(i,j-1)])
    def edge(u,v):
        return (u,v) if u%2==0 else (v,u)
    W = []
    for f in faces:
        W.append({x:3-sum(bonds[edge(x,f[j])] for j in (i-1,(i+1)%6)) for i,x in enumerate(f)})
    def anti(x,y):
        return sum(x[i]!=y[i] for i in x.keys() & y.keys())%2
    assert all(not anti(x,y) for x,y in combinations(W,2))
    seen=set()
    for (u,v),c in bonds.items():
        assert all(not anti({u:c,v:c},w) for w in W)
        pairs=[tuple(k for k,w in enumerate(W) if anti({i:c},w)) for i in (u,v)]
        assert pairs[0]==pairs[1] and len(pairs[0])==2
        assert pairs[0] not in seen
        seen.add(pairs[0])
    assert all(sum(i in e for e in seen)==6 for i in range(len(faces)))
    print("L, spins, plaquettes, distinct toggle pairs",L,2*L*L,len(W),len(seen))
for L in (6,12,18):
    verify(L)
assert 3*24*7*18*16<=2*80000
assert 12**2*4*4==2304
print("commutator and contraction constants OK")
