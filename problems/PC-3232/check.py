"""Finite checks using a rational approximant and exact integer coordinates."""
from math import comb, isqrt
from random import Random

M=10**17
alpha=isqrt(2*M*M)-M
rng=Random(3232)
def sample(n,sign):
    a,b,c=[rng.randrange(M) for _ in range(3)]
    return [i*M+(a+b*i+c*comb(i,2)+sign*alpha*comb(i,3))%M for i in range(n)]
def verify(x,s):
    g=[b-a for a,b in zip(x,x[1:])]
    assert min(g)>=0 and max(g)<=2*M
    assert max(y-i*M for i,y in enumerate(x))-min(y-i*M for i,y in enumerate(x))<=M
    assert all((v-2*w+z-s*alpha)%M==0 for v,w,z in zip(g,g[1:],g[2:]))
def optimum(x,y,delta):
    best=0
    for sign in (1,-1):
        a=sorted(u-sign*v for u in x for v in y)
        left=0
        for right,t in enumerate(a):
            while t-a[left]>2*delta:
                left+=1
            best=max(best,right-left+1)
    return best/len(x)
x=sample(500,1)
for sign in [1,-1]:
    y=sample(500,sign)
    verify(x,1)
    verify([-z for z in reversed(x)],1)
    verify([2*i*M-z for i,z in enumerate(x)],-1)
    verify(y,sign)
    for n in [100,250,500]:
        print("sign, n, exact finite optimum, limiting baseline",sign,n,optimum(x[:n],y[:n],M//10),.2)
for n in [5,15,50]:
    for sign,k in [(1,3),(-1,28)]:
        z=[sign*i+k for i in range(n)]
        keys=[(i+j,i*i+j*j) for i in z for j in z]
        from collections import Counter
        assert sum(v*v for v in Counter(keys).values())==2*n*n-n
print("Fourth moment multiplicities and geometry verified")
