"""Exact iteration of finite-state absorption equations (two-column comb)."""
from fractions import Fraction as F
from collections import deque
from math import log, sqrt
# spine sites 0 and 1, teeth 2 and 3. A negative count denotes a sleeper.
nb=[[-1,1,2],[0,-1,3],[0],[1]]
def law(q):
    root=(1,)*4
    todo=deque([root])
    P={}
    while todo:
        a=todo.popleft()
        if a in P:continue
        P[a]={}
        i=next((i for i,x in enumerate(a) if x>0),None)
        if i is None:continue
        def add(b,p):
            b=tuple(b)
            P[a][b]=P[a].get(b,0)+p
            todo.append(b)
        if a[i]==1:
            b=list(a);b[i]=-1
            add(b,1-q)
        for j in nb[i]:
            b=list(a);b[i]-=1
            if j>=0:b[j]=abs(b[j])+1
            add(b,(q if a[i]==1 else F(1))/len(nb[i]))
    # Eliminate transient states except the source, then normalize its self-loop.
    for a in list(P):
        if a==root or not P[a]:continue
        row=P.pop(a)
        den=1-row.pop(a,0)
        for r in P.values():
            if a in r:
                w=r.pop(a)/den
                for j,p in row.items():r[j]=r.get(j,0)+p*w
    r=P[root]
    den=1-r.pop(root,0)
    return {tuple(-x for x in j):v/den for j,v in r.items()}
for q in [F(1,2),F(5,6),F(31,32)]:
    d=law(q)
    assert sum(d.values())==1
    ratios=[]
    for a,v in d.items():
        for i in [0,1]:
            if a[i]==1 and not a[i+2]:
                b=list(a);b[i]=0;b[i+2]=1
                ratios.append(d.get(tuple(b),0)/v)
    print("jump probability",q,"smallest tooth/spine swap ratio",min(ratios))
    assert min(ratios)>=q/3
for k in range(2,27):
    lam=F(1,10)
    for c in (F(1),F(3,7)):
        mu=c*k*lam
        assert lam*c/F(1,k)==mu
print("reversal frequency bound",round(log(3*sqrt(2)/4)/log(1.5),8))
