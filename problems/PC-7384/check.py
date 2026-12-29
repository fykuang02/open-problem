"""Exhaustive tiny graphs. Positive integers are active counts, -1 a sleeper."""
from fractions import Fraction as F
from itertools import product,combinations
from collections import deque
from sympy import Matrix
p=F(1,2)
def solve(G,m,avoid=None):
    n=len(G)
    initial=[s for s in product(range(m+1),repeat=n) if sum(s)==m]
    outputs=list(combinations(range(n),m))
    q=deque(initial); edges={}
    while q:
        s=q.popleft()
        if s in edges:continue
        edges[s]=[]
        if avoid is not None and s[avoid]:continue
        if max(s)<=0:continue
        i=next(k for k,t in enumerate(s) if t>0)
        if s[i]==1:
            v=list(s);v[i]=-1
            edges[s].append((tuple(v),p))
        for j in G[i]:
            v=list(s);v[i]-=1;v[j]=abs(v[j])+1
            edges[s].append((tuple(v),(1-p if s[i]==1 else F(1))/len(G[i])))
        q.extend(x for x,w in edges[s])
    ids={s:i for i,s in enumerate(edges)}
    A=Matrix.eye(len(ids)); B=Matrix.zeros(len(ids),len(outputs))
    for s,i in ids.items():
        if avoid is not None and s[avoid]:continue
        if max(s)<=0:
            B[i,outputs.index(tuple(k for k,t in enumerate(s) if t))]=1
        for z,w in edges[s]:A[i,ids[z]]-=w
    U=A.inv()*B
    return {s:list(U.row(ids[s])) for s in initial},outputs
graphs=[[[1],[0,2],[1,3],[2]],[[1,3],[0,2],[1,3],[0,2]]]
for G in graphs:
    n=len(G);delta=max(map(len,G));diam=3 if len(G[0])==1 else 2
    for m in range(1,n):
        h,O=solve(G,m)
        TV=lambda a,b:sum(abs(x-y) for x,y in zip(h[a],h[b]))/2
        simple=[s for s in h if max(s)==1]
        D=max(TV(a,b) for a,b in combinations(h,2))
        assert D==max(TV(a,b) for a,b in combinations(simple,2))
        d=max(abs(sum(w-v for U,w,v in zip(O,h[a],h[b]) if i in U))
              for i in range(n) for a,b in combinations(simple,2)
              if sum(abs(x-y) for x,y in zip(a,b))==2)
        A=0
        for i in range(n):
            u,_=solve(G,m-1,i)
            av=max(sum(w) for w in u.values())
            assert av==max(sum(w) for a,w in u.items() if max(a)<=1)
            A=max(A,av)
        assert max(p**(m+1)/delta,p*(p/delta)**min(diam,m)*A)<=d<=D<=m*(2*n*n)*A
        print("graph", "cycle" if diam==2 else "path", "mass",m,"avoid",A,"one site",d,"TV",D)
