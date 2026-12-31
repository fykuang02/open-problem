"""Exhaust the guard shifts and test path and cycle identities over rationals."""
from fractions import Fraction as Q
from itertools import product
g={}
for i,j in product(range(-1,2),repeat=2):
    if not i and not j:
        continue
    for a,b in product(range(2),repeat=2):
        g[2*i+a,2*j+b]=(0,1-2*b) if i==1 and j>=0 else (1-2*a,0)
assert len(g)==32
for i in range(-3,4):
    row=[]
    for j in range(-3,4):
        B=sum(g[x-i,y-j]!=v for (x,y),v in g.items() if (x-i,y-j) in g)
        assert (B==0)==(i==j==0)
        row.append(B)
    print(*row)
p=Q(2,5)
v=p*(1-p)
for rho in (Q(-3,7),Q(4,9)):
    for n in range(3,9):
        Z=Zc=mean=cov=0
        for ids in product((0,1),repeat=n):
            X=[j-p for j in ids]
            w=Q(1)
            for j in ids:
                w*=p if j else 1-p
            for i in range(n-1):
                w*=1+rho*X[i]*X[i+1]
            Z+=w
            Zc+=w*(1+rho*X[-1]*X[0])
            mean+=w*X[-1]
            cov+=w*X[0]*X[-1]
        assert Z==1 and mean==0
        assert Zc==1+(rho*v)**n and cov==v*(rho*v)**(n-1)
print('all 48 exclusions and 12 path/cycle tests passed')
