"""Enumerate moves independently of the integer-slope test."""
from itertools import product
from collections import defaultdict

def invariants(x,q,L):
    t=[0]
    for i,z in enumerate(x):
        t.append(t[-1]+z-q*i)
    return tuple(min(u-a*i for i,u in enumerate(t)) for a in range(-q*len(x),L+2))

def certify(state,q):
    safe=set()
    for r,n in enumerate(state):
        if n:continue
        if any(q*sum(state[r-h:r])>=h for h in range(1,r+1)):continue
        if any(q*sum(state[r+1:r+1+h])>h for h in range(1,len(state)-r)):continue
        safe.add(r)
    return safe

def check(L,d,k):
    groups=defaultdict(list)
    for x in product(range(d),repeat=k):
        groups[sum(x),sum(i*a for i,a in enumerate(x))].append(x)
    moves={x:T for T in groups.values() for x in T}
    seen=set()
    components=cert=0
    for seed in product(range(d),repeat=L):
        if seed in seen:continue
        todo=[seed]
        seen.add(seed)
        components+=1
        support=set()
        frozen=set()
        key=None
        while todo:
            x=todo.pop()
            y=[i+1 for i,n in enumerate(x) for _ in range(n)]
            s=invariants(y,k-2,L)
            if key is None:key=s
            assert key==s
            support.update(i for i,n in enumerate(x) if n)
            frozen.update(certify(x,k-2))
            for i in range(L-k+1):
                for t in moves[x[i:i+k]]:
                    z=x[:i]+t+x[i+k:]
                    if z not in seen:
                        seen.add(z)
                        todo.append(z)
        assert frozen.isdisjoint(support)
        cert+=len(frozen)
    print('L d k',L,d,k,'states',len(seen),'components',components,'certified pairs of component and empty site',cert)
for args in [(6,4,3),(7,3,4),(8,2,5),(8,2,6)]:
    check(*args)
