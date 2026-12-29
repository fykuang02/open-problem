"""Check a finite-degree cutoff, its amplification and the Gram endpoint."""
from math import pi,ceil,acos,cos,sin,comb,exp
from fractions import Fraction as F

def cutoff(x,u,v,m):
    y=acos((u+v)/2)
    z=acos(x)
    return 1-y/pi - 2/pi*sum((1-k/m)*sin(k*y)*cos(k*z)/k for k in range(1,m))

def amplify(x,r):
    return sum(comb(r,i)*x**i*(1-x)**(r-i) for i in range(r//2+1,r+1))

for u,v in [(-1,-0.75),(-0.5,-0.4375),(-0.25,-0.234375)]:
    m=ceil(8*pi/(v-u))
    grid=[-1+i/200 for i in range(401)]+[u,v]
    B=[cutoff(x,u,v,m) for x in grid]
    assert min(B)>=-1e-13 and max(B)<=1+1e-13
    err=max([1-b for x,b in zip(grid,B) if x<=u]+[b for x,b in zip(grid,B) if x>=v])
    assert err<=.25
    assert amplify(err,17)<=exp(-17/8)
    print('thresholds',u,v,'Fejer order',m,'grid outer error',round(err,7))

checks=0
for i in range(1,1001):
    eps=F(i,1000)
    n=2//eps+2
    delta=eps/(2*(n-2))
    assert delta>=eps**2/4
    assert -eps+(n-2)*delta==-eps/2
    assert 1-(n-1)*eps/2<0
    for p in (F(0),F(1,10),F(1)):
        e=F(1,16)
        assert 1-(n-(p+n-1)*(1-e))/(1-e)==p-n*e/(1-e)
        checks+=1
print('exact recursion checks',checks)
