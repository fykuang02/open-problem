"""Enumerate a rooted multigraph and check the exact diagonal products."""
from fractions import Fraction as F
from itertools import combinations
from collections import Counter
E=[(0,1),(0,1),(0,2),(1,2),(1,3),(2,3),(3,4),(2,4),(1,4)]
V=set(range(5))
def tree(T):
    reach={0}
    for _ in V:
        for i in T:
            if reach.intersection(E[i]): reach.update(E[i])
    return reach==V
trees=[set(T) for T in combinations(range(len(E)),4) if tree(T)]
def diag(A,v):
    S=sorted(V-A)
    H=[[F(sum((int(i==a)-int(i==b))*(int(j==a)-int(j==b)) for a,b in E))
        for j in S]+[F(i==v)] for i in S]
    for j in range(len(S)):
        H[j]=[x/H[j][j] for x in H[j]]
        for i in range(len(S)):
            if i!=j:H[i]=[a-H[i][j]*b for a,b in zip(H[i],H[j])]
    return H[S.index(v)][-1]
m=Counter()
def visit(x,A,path,w):
    assert w==F(sum(set(path)<=T for T in trees),len(trees))
    m[x]+=w
    for i,e in enumerate(E):
        if x in e:
            y=sum(e)-x
            if y not in A:visit(y,A|{y},path+[i],w*diag(A,y))
visit(0,{0},[],F(1))
assert all(m[x]==1 for x in V)
print(len(trees),"trees, masses by endpoint",list(map(str,sorted(m.values()))))
