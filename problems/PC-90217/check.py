"""Exact small-tree projection test. This bounded leaf law tests only the identity."""
from fractions import Fraction as Q
from collections import defaultdict
N = 8
def F(x):
    a = [2*((x >> i) & 1) for i in range(N)]
    while len(a) > 1:
        a = [max(0, u+v-1) for u,v in zip(a[::2],a[1::2])]
    return a[0]
v = list(map(F,range(2**N)))
w = [sum(a * (-1)**((x&s).bit_count()) for x,a in enumerate(v))**2 for s in range(2**N)]
z = sum(w[1:])
for d in range(4):
    k = N >> d
    mask = (1 << k)-1
    sums = defaultdict(int)
    for x,a in enumerate(v):
        sums[x&mask] += a
    p = Q((1<<d)*((1<<k)*sum(y*y for y in sums.values()) - sum(v)**2),z)
    assert p == Q(sum(w[s] for s in range(1,len(w)) if any(s & (mask << j) == s for j in range(0,N,k))),z)
    print("depth",d,"block probability",p)

    keeps=[Q(j+1,1+(1<<d)) for j in range(1<<d)]
    approx=sum(w[s]*r**s.bit_count() for s in range(1,len(w)) for r in keeps)/((1<<d)*z)
    # Direct conditional expectation over product resampling, one bit at a time.
    noisy=list(map(Q,v))
    for i in range(N):
        r=keeps[i//k]
        noisy=[(1+r)/2*x+(1-r)/2*noisy[j^(1<<i)] for j,x in enumerate(noisy)]
    true=(len(v)*sum(x*y for x,y in zip(v,noisy))-sum(v)**2)/z
    assert abs(true-approx)<=1-p
    print("heterogeneous error bound passed")
