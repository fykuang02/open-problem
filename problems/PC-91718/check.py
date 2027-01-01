"""Exhaustive finite checks. Standard library only."""
from itertools import combinations
from fractions import Fraction
from collections import deque

def distances(n,edges):
    g=[[] for i in range(n)]
    for u,v in edges:
        g[u].append(v)
        g[v].append(u)
    D=[]
    for s in range(n):
        d=[None]*n
        d[s]=0
        q=deque([s])
        while q:
            v=q.popleft()
            for w in g[v]:
                if d[w] is None:
                    d[w]=d[v]+1
                    q.append(w)
        D.append(d)
    return D

def components_equiv(n,edges):
    dist=distances(n,edges)
    return {(i,j) for i,j in combinations(range(n),2) if dist[i][j] is not None}

# Conductances 2**(-energy units), so the fixed gap bound is rational.
n=5
edges=list(combinations(range(n),2))
energy=dict(zip(edges,[3,4,23,28,21,30,29,1,25,5]))
low,high=5,17
P=components_equiv(n,[e for e in edges if energy[e]<=low])
Z=W=Fraction(0)
count=0
for t in combinations(edges,n-1):
    if len(components_equiv(n,t))<len(edges):continue
    count+=1
    wt=Fraction(1,2**sum(energy[e] for e in t))
    Z+=wt
    if P-components_equiv(n,[e for e in t if energy[e]<=high]):
        W+=wt
        pairs=[]
        for e in t:
            if energy[e]<=high:continue
            rem=set(t)-{e}
            joins=components_equiv(n,rem)
            for f in edges:
                if energy[f]<=low and f not in joins:
                    assert len(components_equiv(n,rem|{f}))==len(edges)
                    assert 2**(energy[e]-energy[f])>=2**(high-low)
                    pairs.append((e,f))
        assert pairs
assert count==125 and 0<W*2**(high-low)<=n**4*Z
print("exchange checks",count,"trees, positive exceptional mass bounded")

# K4 with path lengths 1,2,3,1,2,1 and a pendant path of length 2.
n=4
chains={}
for (i,j),length in zip(combinations(range(4),2),(1,2,3,1,2,1)):
    path=[i]+list(range(n,n+length-1))+[j]
    n+=length-1
    chains[i,j]=set(zip(path,path[1:]))
A=set.union(*chains.values())|{(4,n),(n,n+1)}
n+=2
count=0
for mask in range(2**len(A)):
    f={e for i,e in enumerate(sorted(A)) if mask>>i&1}
    D=distances(n,f)
    components=sum(all(D[i][j] is None for j in range(i)) for i in range(n))
    if len(f)+components!=n:continue
    count+=1
    retained=[e for e,c in chains.items() if c<=f]
    d=distances(4,retained)
    K=max(x for row in d for x in row if x is not None)
    for (i,j) in combinations(range(4),2):
        assert (D[i][j] is None)==(d[i][j] is None)
        if d[i][j] is not None:assert d[i][j]<=D[i][j]<=3*d[i][j]
    diam=max(x for row in D for x in row if x is not None)
    assert K<=diam<=3*K+2*2+2*2
print("subdivided K4 forests",count)
