"""Entropy certificate, in nats. Python standard library."""
from math import log, comb, sqrt, pi, ceil
from itertools import product
from random import Random


def entropy(weights):
    s = sum(weights)
    return -sum(w/s*log(w/s) for w in weights if w>0)


def budget(n):
    return n*log(2)-log(comb(n,n//2))


print("N   gap   P(S<=ln2) bound if deficit=1   gap-0.5ln(pi*N/2)")
for n in (16,64,256,1024,4096,16384):
    gap=budget(n)
    print(n,"%.7f %.7f %+.7f"%(gap,min(1,(1+log(2))/(gap-log(2))),
                                gap-0.5*log(pi*n/2)))

print("N  active charges W   log W    spatial deficit   global heavy deficit")
for m in (16,64,256,1024,4096):
    n=2*m
    t=int(sqrt(m)/2)
    W=2*t+1
    M=comb(m,m//2+t)
    logD=2*(log(W)+log(M))
    delta=n*log(2)-logD
    dH=log(comb(n,m))-log(W)-2*log(M)
    print(n,W,"%.6f %.6f %.6f"%(log(W),delta,dH))
    assert min(delta,dH)>-1e-10 and log(W)+delta >= budget(n)


def verify(m,t):
    W=2*t+1
    M=comb(m,m//2+t)
    left=set()
    right=set()
    for a,b,i,j in product(range(W),range(W),range(M),range(M)):
        left.add((a,i,b,j))
        right.add((m//2+t-a,j,m//2+t-b,i))
    assert len(left)==len(right)==(W*M)**2
    from cmath import exp
    for k in range(1,W):
        assert abs(sum(exp(2j*pi*k*b/W) for b in range(W)))<1e-12
    print("explicit row/column count",m,len(left))


verify(4,1)
verify(8,1)

# Diagonal left reductions after heavy dephasing. A realization can use
# one separate light-right basis label per light-left label, and per
# heavy-left record if needed. The checks test the entropy mixture step.
rng=Random(8780)
for step in range(1000):
    # Four heavy strings, two possible left heavy values, 64 light slots.
    ws=[rng.random()**4 for _ in range(4)]
    ws=[p/sum(ws) for p in ws]
    rho=[0.]*128
    s=[]
    for h,p in enumerate(ws):
        k=rng.randint(1,64)
        spec=[rng.random()**(1+15*rng.random()) for j in range(k)]
        s.append(entropy(spec))
        for i,v in zip(rng.sample(range(64),k),spec):
            rho[64*(h//2)+i]+=p*v/sum(spec)
    gap=log(128/4)
    delta=log(128)-entropy(rho)
    assert sum(w*max(gap-z,0) for w,z in zip(ws,s))<=delta+log(2)+1e-12
print("1000 mixture checks passed")
