from itertools import permutations
from fractions import Fraction as F

def mul(a,b):
    return [[sum(u*v for u,v in zip(row,col)) for col in zip(*b)] for row in a]
def add(a,b,s=1):
    return [[x+s*y for x,y in zip(r,t)] for r,t in zip(a,b)]
def comm(a,b):
    return add(mul(a,b),mul(b,a),-1)
for n in (3,4):
    basis=list(permutations(range(1,n+1)))
    def A(i,j):
        a=[[0]*len(basis) for _ in basis]
        for k,u in enumerate(basis):
            z=list(u)
            z[i],z[j]=z[j],z[i]
            x=F(u[j],u[i]-u[j])
            a[k][basis.index(tuple(z))]=x
            a[k][k]=-x
        return a
    i=[[int(x==y) for y in basis] for x in basis]
    u,v,w=A(0,1),A(0,2),A(1,2)
    cyb=add(add(comm(u,v),comm(u,w)),comm(v,w))
    assert not any(map(any,cyb))
    d=add(u,v)
    if n==4:
        d=add(d,A(0,3))
    for s in (F(0),F(1,7)):
        pen=[[a*(1-s*x[0]) for a in row] for x,row in zip(basis,d)]
        p=i
        for j in range(n):
            p=mul(p,add(pen,i,-j))
        assert not any(map(any,p))
    print('Exact assignment algebra passed at n =',n)
