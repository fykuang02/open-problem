"""Exact coefficient checks for the memory kernel and local tilt."""
from fractions import Fraction as F
from math import comb
from collections import defaultdict

def step(x):
    y=defaultdict(F)
    for i,v in x.items():
        for j in (i-1,i+1):y[j]+=v/2
    return y
for q in (2,3,7):
    alpha=F(2*q,q*q+1)
    d=F(1,4096)
    b=d/alpha**2
    a=(1+d)/2
    assert a*a>b
    prev={}
    now={0:F(1)}
    walk=now
    for n in range(1,41):
        new={i:(1+d)*v-b*prev.get(i,0) for i,v in step(now).items()}
        walk=step(walk)
        for i,v in new.items():
            k=(n+i)//2
            val=sum((a*a-b)**s*a**(n-2*s)*comb(k,s)*comb(n-k,s)
                    for s in range(min(k,n-k)+1))
            assert 0<=v==val<=(1+d)**n*walk[i]
        prev,now=now,new
    print('q',q,'kernel and domination checks through n=40')
    for N in (5,8,13):
        prev={i:F(1,2) for i in range(-N,N+1)}
        now={i:F((i+N+1)**2) for i in range(-N,N+1)}
        x=now
        kernels=[{0:F(1)}]
        sources=[]
        for n in range(1,N+1):
            y=step(now)
            new={i:((1+d)*v-b*prev.get(i,0)) if abs(i)<=2 else v for i,v in y.items()}
            assert min(new.values())>=0
            sources.append({i:new[i]-(1+d)*v+b*prev.get(i,0) for i,v in y.items()})
            if n==1:
                sources[-1]={i:new[i]-(1+d)*v for i,v in y.items()}
            kernels.append({i:(1+d)*v-(b*kernels[-2].get(i,0) if n>1 else 0)
                            for i,v in step(kernels[-1]).items()})
            prev,now=now,new
        for j in (-1,0,1):
            val=sum(v*x.get(j-i,0) for i,v in kernels[-1].items())
            val+=sum(v*s.get(j-i,0) for r,s in enumerate(sources)
                     for i,v in kernels[N-r-1].items())
            assert val==now[j]
    print('localized forcing identity OK')

ratio=F(27,10)
assert 2/ratio**11+64/ratio**40<F(1,20000)
assert 9/ratio**26<F(1,10**6)
assert 32*(2*12+3)*32**2==27*2**20//32
print('uniform constants H=32, R=12, N0=2^40 checked')
