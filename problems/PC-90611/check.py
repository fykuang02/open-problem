from fractions import Fraction as F
from itertools import product
from math import comb
def check(prob,mask):
    k=len(prob)
    losses=F(1,8*k)
    def masses(mask):
        p=[F(1)]+[F(0)]*k
        for j,v in enumerate(prob):
            if mask>>j&1:
                p=[p[i]*(1-v)+(p[i-1]*v if i else 0) for i in range(k+1)]
        return p
    p=masses((1<<k)-1)
    q=masses(mask)
    z=[(1-losses)*a+losses*b for a,b in zip(p,q)]
    def excess(x,r):
        return sum((j-r-1)*x[j] for j in range(r+1,k+1))/sum(x[r+1:])
    for r in range(1,k):
        if sum(p[r+1:]):
            assert excess(p,r)<=(1-F(1,4*k))*excess(p,0)
            assert excess(z,r)<=excess(z,0)
count=0
for k in range(2,9):
    for j in range(1,9):
        prob=[F((j*(i+1)+i*i)%11,10) for i in range(k)]
        for mask in range(1,1<<k):
            check(prob,mask)
            count+=1
print("port loss tests",count)
for k in (32,48,64,96,128):
    bound=sum(F(comb(k+1,j),2**(j*(k+1-j))) for j in range(1,(k+1)//2+1))
    assert bound<F(1,8*k)
print("clique disconnection checks",5)
