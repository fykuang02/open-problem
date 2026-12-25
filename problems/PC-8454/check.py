"""Exhaustive direct dynamics and independent Fourier counts. Standard library."""
from collections import Counter
from math import gcd

def start(n,s):
    if n==0:
        if s==0:yield ()
        return
    for a in range(max(0,s-3*(n-1)),min(3,s)+1):
        for w in start(n-1,s-a):yield (a,)+w

def step(z):
    f=tuple(int(x>=2) for x in z)
    n=len(z)
    return tuple(x-2*f[j]+f[j-1]+f[(j+1)%n] for j,x in enumerate(z))

def count(z):
    n=len(z)
    m=(-sum(j*(a-1) for j,a in enumerate(z)))%n
    seen={}
    while z not in seen:
        seen[z]=len(seen)
        z=step(z)
    t=len(seen)-seen[z]
    assert n%t==0 and m*t%n==0
    assert (t==1)==(m==0) and (t==2)==(2*m==n)
    h=[0]
    for a in z:h.append(h[-1]+a-1)
    assert max(h)-min(h)<=1 and sum(h[1:])%n==m
    assert sum(v>=2 for v in z)==min(m,n-m)
    return t,m

def fourier(n,q):
    a=[1]+[0]*n
    r=q//gcd(q,2)
    for j,c,sign in ((q,n//q,-(-1)**q),(2*r,n//r,-(-1)**r)):
        for _ in range(c):
            for k in range(n,j-1,-1):a[k]+=sign*a[k-j]
    return a[n]

for n in range(3,11):
    hist=Counter()
    mcnt=Counter()
    for z in start(n,n):
        t,m=count(z)
        hist[t]+=1
        mcnt[m]+=1
    total=sum(hist.values())
    assert total==fourier(n,1)
    for j in range(1,n):
        q=n//gcd(n,j)
        assert abs(fourier(n,q))<=2**n
    for m in (0,n//2) if n%2==0 else (0,):
        assert n*mcnt[m]==sum((-1)**(j*(n-1+int(m!=0)))*fourier(n,n//gcd(n,j)) for j in range(n))
    print(n,total,sorted(hist.items()))
