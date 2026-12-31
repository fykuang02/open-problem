from itertools import product
from math import sqrt
L=4
V=list(product(range(L),repeat=2))
steps=[(1,0),(0,1),(1,-1)]
def add(x,a):
    return tuple((u+v)%L for u,v in zip(x,a))
def edge(x,y):
    return tuple(sorted((x,y)))
edges={edge(x,add(x,a)) for x in V for a in steps}
def coverings(S):
    if not S:
        yield frozenset()
        return
    x=min(S)
    for y in sorted(S-{x}):
        if edge(x,y) in edges:
            for p in coverings(S-{x,y}):
                yield p|{edge(x,y)}
basis=list(coverings(set(V)))
idx={f:i for i,f in enumerate(basis)}
T=[];Q=[]
for x in V:
    for j in range(3):
        a,b=steps[j-1],steps[j]
        y,z=add(x,a),add(x,b)
        w=add(y,b)
        u={edge(x,y),edge(z,w)}
        v={edge(x,z),edge(y,w)}
        Q.append({x,y,z,w})
        T.append([idx[f^(u|v)] if u<=f or v<=f else idx[f] for f in basis])
A=[[k for k,t in enumerate(Q) if k!=i and s&t] for i,s in enumerate(Q)]
assert max(map(len,A))<=44
assert all(p[p[i]]==i for p in T for i in range(len(p)))
for i,p in enumerate(T):
    for j,q in enumerate(T):
        if not Q[i]&Q[j]:
            assert all(p[q[x]]==q[p[x]] for x in range(len(p)))
def sq(f):
    return sum(t*t for t in f)
def proj(f,p):
    return [(x-f[j])/2 for x,j in zip(f,p)]
f=[float((j*j+3*j)%17-8) for j in range(len(basis))]
old=sq(f)
E=[0.]*len(T)
for alpha,order in [(0.25,range(len(T))),(0.75,reversed(range(len(T))))]:
    for i in order:
        v=proj(f,T[i])
        E[i]+=alpha*sq(v)
        f=[x-alpha*y for x,y in zip(f,v)]
assert 0<sum(E)<=old-sq(f)+1e-8
for i,p in enumerate(T):
    assert sqrt(sq(proj(f,p)))<=sqrt(E[i])+sum(sqrt(E[k]) for k in A[i])+1e-10
print("4 by 4 coverings, lozenges, maximum conflict degree", len(basis),len(T),max(map(len,A)))
print("Exposure loss and actual loss",round(sum(E),6),round(old-sq(f),6))
