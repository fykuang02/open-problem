"""Compare (2) with exact tree-by-tree connectivity on a weighted graph."""
from fractions import Fraction as F
from itertools import combinations,product
V=tuple(range(5))
E=[(0,1),(0,2),(1,2),(1,3),(2,3),(2,4),(3,4)]
g=[2,3,5,7,11,13,17]
def det(a):
    if not a:return 1
    return sum((-1)**j*x*det([row[:j]+row[j+1:] for row in a[1:]]) for j,x in enumerate(a[0]))
def tau(vs,es):
    mat=[[F(0) for _ in vs] for _ in vs]
    for a,b,x in es:
        i,j=vs.index(a),vs.index(b)
        mat[i][i]+=x
        mat[j][j]+=x
        mat[i][j]-=x
        mat[j][i]-=x
    return det([row[:-1] for row in mat[:-1]])
def formula(u,v,p):
    ans=0
    for bits in product([0,1],repeat=len(V)):
        S=[x for x in V if bits[x]]
        if u not in S or v not in S:continue
        block=[]
        rest=[]
        for (a,b),w,q in zip(E,g,p):
            if a in S and b in S:block.append((a,b,w*q))
            elif a in S or b in S:rest.append((-1,b if a in S else a,w*(1-q)))
            else:rest.append((a,b,w))
        ans+=tau(S,block)*tau([-1]+[x for x in V if x not in S],rest)
    return ans
def direct(u,v,p):
    ans=0
    for J in combinations(range(len(E)),len(V)-1):
        parent={u: F(1)}
        w=1
        for i in J:w*=g[i]
        for _ in V:
            for i in J:
                a,b=E[i]
                if a in parent and b not in parent:parent[b]=parent[a]*p[i]
                if b in parent and a not in parent:parent[a]=parent[b]*p[i]
        if len(parent)==len(V):ans+=parent[v]*w
    return ans
count=0
for p in [[F(1)]*7,[F(3,4)]*7,[F(x,6) for x in range(7)],[F(0),F(1),F(1),F(0),F(1),F(0),F(1)]]:
    for u,v in combinations(V,2):
        assert formula(u,v,p)==direct(u,v,p)
        count+=1
print("Exact weighted forest comparisons:",count)
