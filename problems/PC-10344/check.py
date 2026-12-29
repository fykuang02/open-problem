"""Exact absorbing-chain tests on small directed graphs with partial diversion."""
from fractions import Fraction as F
from itertools import product
from sympy import Matrix
def law(P,s):
    n=len(P);active={s:0};rows=[];todo=[s]
    while todo:
        t=todo.pop(0);r=[]
        if max(t)>0:
            i=next(i for i,a in enumerate(t) if a>0)
            if t[i]==1:
                u=list(t);u[i]=-1;r.append((tuple(u),F(1,2)))
            for j in P[i]:
                u=list(t);u[i]-=1
                if j!=n:u[j]=abs(u[j])+1
                r.append((tuple(u),F(1 if t[i]==1 else 2,2*len(P[i]))))
            for u,w in r:
                if u not in active:active[u]=len(active);todo.append(u)
        rows.append(r)
    M=Matrix.eye(len(rows));B=Matrix.zeros(len(rows),sum(s))
    for u,i in active.items():
        if not rows[i]:
            for j in range(u.count(-1)):B[i,j]=1
        for v,w in rows[i]:M[i,active[v]]-=w
    return list((M.inv()*B).row(0))
def reach(P,i,z=-1):
    R={i} if i!=z else set()
    for _ in P:R.update(j for a in list(R) if a<len(P) for j in P[a] if j!=z)
    return R
def predicts(P,Q,s,v):
    n=len(P);tokens=[i for i,x in enumerate(s) for _ in range(x)]
    B=reach(P,v)-{n}
    if 0 in B:return any(0 in reach(P,i) for i in tokens)
    for z in B:
        for i in range(len(tokens)):
            if 0 not in reach(Q,tokens[i],z):continue
            others=tokens[:i]+tokens[i+1:]
            for dest in product(*(reach(Q,k,z) for k in others)):
                ends=[w for w in dest if w!=n]
                if len(ends)==len(set(ends)):return True
    return False
graphs=[[[1],[3],[1]],[[1,3],[0,2],[3]],[[1,1],[2],[3]],[[0,1],[2],[3]],[[1],[2,3],[1]]]
for P in graphs:
    Q=[list(r) for r in P];v=Q[0][0];Q[0][0]=3
    count=0
    for s in product(range(4),repeat=3):
        if not 1<=sum(s)<=3:continue
        a,b=law(P,s),law(Q,s)
        assert all(u>=w for u,w in zip(a,b))
        assert (a!=b)==predicts(P,Q,s,v)
        if a!=b:
            count+=1
            if max(s)==1:assert a[-1]>b[-1]
            if 0 in reach(P,v):
                assert a[0]>b[0]
                if max(s)==1:assert all(u>w for u,w in zip(a,b))
    print("rows",P,"strict cases",count,"of 19")
print("blocking example",law(graphs[0],(1,0,2)),law([[3],[3],[1]],(1,0,2)))
