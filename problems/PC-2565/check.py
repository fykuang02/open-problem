"""Finite tests of the sparse-fault argument. Use exact maximal bad evolution."""
from itertools import product
from random import Random

def trial(D,L,K,faults):
    sites=list(product(range(1,L+1),repeat=D))
    T=2*D*L+10*K*K+3
    assert len(faults)<=K
    neighbours={x:[tuple(a+s*(j==k) for j,a in enumerate(x)) for k in range(D) for s in (-1,1)] for x in sites}
    bad={(x,-(sum(x)%2)) for x in sites}
    labels=set()
    spontaneous=[]
    for t in range(1,T+1):
        for x in sites:
            if (sum(x)-t)%2:continue
            prev=[y for y in neighbours[x] if (y,t-1) in bad]
            if len(prev)>=D+1:
                assert any(sum(y)==sum(x)-1 for y in prev)
                assert any(sum(y)==sum(x)+1 for y in prev)
            elif (x,t) in faults:
                labels.add((x,t))
                if not prev and (x,t-2) not in bad:spontaneous.append((x,t))
            else:continue
            bad.add((x,t))
            if t>=2*sum(x):
                frontier={x}
                for j in range(4*K+1):
                    if any((y,t-j) in labels for y in frontier):break
                    frontier={z for y in frontier for z in neighbours[y] if sum(z)==sum(y)-1 and (z,t-j-1) in bad}
                else:raise AssertionError('lower path bound')
            if t>=T-1:
                assert any(0<=t-s<=10*K*K and sum(abs(a-b) for a,b in zip(x,y))<=t-s for y,s in spontaneous)

count=0
for D,L in [(1,6),(2,3),(3,2)]:
    T=2*D*L+13
    for x in product(range(1,L+1),repeat=D):
        for t in range(1,T+1):
            if (sum(x)-t)%2:continue
            trial(D,L,1,{(x,t)})
            count+=1
print("all single-fault schedules",count)
rng=Random(301)
for _ in range(150):
    D,L=2,4
    T=2*D*L+43
    sites=[(x,t) for x in product(range(1,L+1),repeat=D) for t in range(1,T+1) if (sum(x)-t)%2==0]
    trial(D,L,2,set(rng.sample(sites,2)))
print("sampled two-fault schedules 150")
