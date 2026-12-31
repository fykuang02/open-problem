from math import comb
from fractions import Fraction as F

def mult(p,q):
    out=[0]*(len(p)+len(q)-1)
    for i,x in enumerate(p):
        for j,y in enumerate(q):
            out[i+j]+=x*y
    return out

def binom(m):
    return [F(comb(m,j),2**m) for j in range(m+1)]

def power(p,n):
    a=[1]
    for _ in range(n):
        a=mult(a,p)
    return a

for k in range(2,8):
    a,b=[[x*(1+F((-1)**(j+t),2)) for j,x in enumerate(binom(k))] for t in [0,1]]
    assert sum(a)==sum(b)==1
    assert all((sum((x-y)*j**r for j,(x,y) in enumerate(zip(a,b)))==0)==(r<k) for r in range(k+1))
    for m in [0,1,4,20,40]:
        x,y=[mult(p,binom(m)) for p in [a,b]]
        assert sum((u-v)**2/w for u,v,w in zip(x,y,binom(k+m)))==F(1,comb(k+m,k))
    n=4
    P=mult(mult(power(a,n),power(b,n)),binom(8))
    for j in range(n+1):
        Q=mult(mult(power(a,j),power(b,n-j)),binom(8))
        assert mult(Q,mult(power(b,j),power(a,n-j)))==P
    print('matched order',k,'five smoothing identities and five exact sector factorizations')
