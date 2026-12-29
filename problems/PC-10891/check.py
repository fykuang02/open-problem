from fractions import Fraction as F
from math import comb, factorial, prod, isqrt
from itertools import combinations
# Rigorous log bound by the series in z=(x-1)/(x+1) after range reduction.
def rawlog(x,n=24):
    z=(x-1)/(x+1)
    assert 0<=z<=F(1,3)
    v=2*sum(z**(2*j+1)/(2*j+1) for j in range(n))
    return v,v+2*z**(2*n+1)/((2*n+1)*(1-z*z))
def logterm(w,x):
    w,x=F(w),F(x)
    k=0
    while x>=2:x/=2;k+=1
    while x<1:x*=2;k-=1
    return w*rawlog(x)[int(w>=0)]+k*w*rawlog(F(2))[int(k*w>=0)]
p=[F(1,4),F(3,10),F(9,20)]
B=sum(logterm(-x,x) for x in p)
for c,x in [(F(3,2),F(3,2)),(-F(3,40),F(3,20)),(F(63,40),F(63,20)),(-3,6)]:
    B+=logterm(c,x)
b=F(27,5)
expb=sum(b**j/factorial(j) for j in range(40))
root=F(isqrt(21*10**24),10**12)
for j,pj in zip((3,5),p[1:]):
    W=sum(comb(6,m)*(root+F(int(m>j),10**12))**(m-j)/expb**((m-j)**2) for m in range(7))
    B+=logterm(pj,W)
assert B<-F(38,1000)
print('rational upper bound is below -0.0380')
def match(V):
    if not V:
        yield ()
        return
    for i in range(1,len(V)):
        for t in match(V[1:i]+V[i+1:]):
            yield ((V[0],V[i]),)+t
def pair(n):
    return prod(range(1,n,2))
cnt=[0]*5
for config in match(tuple(range(10))):
    chosen=sorted(x for x,y in config if x<6<=y)
    if chosen==list(range(len(chosen))):
        cnt[len(chosen)]+=1
for c in (0,2,4):
    assert cnt[c]==comb(4,c)*factorial(c)*pair(6-c)*pair(4-c)
print('matching counts for fixed crossing set',cnt)
