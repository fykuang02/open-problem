"""Finite folding, including the end of each sweep. No spin-front data assumed."""
from bisect import bisect_left
from itertools import accumulate
import math
for alpha in (.4,.55):
    m=[math.ceil((j+1)**(alpha/(1-alpha))) for j in range(460)]
    a=[0]+list(accumulate(m)); order=[]
    for h in (a[1],a[2]):
        order.extend(range(h))
        order.extend(range(h-1,-1,-1))
    for i in range(len(m)-2):
        order.extend(range(a[i],a[i+3]))
        order.extend(range(a[i+3]-1,a[i+1]-1,-1))
    assert max(abs(v-u) for u,v in zip(order,order[1:]))==1
    n=a[450];vis=[[] for _ in range(n)]
    for s,u in enumerate(order):
        if u<n:vis[u].append(s)
    assert all(len(v)==5 for v in vis)
    F=[v[0] for v in vis]; G=[v[-1] for v in vis]
    assert F==sorted(F) and G==sorted(G)
    for j in range(100,450):
        for k in [0,m[j]//2,m[j]-1]:
            u=a[j]+k
            assert F[u]<=5*u-m[j] and G[u]>=5*u+m[j]
    assert sum(bisect_left(F,y)-bisect_left(G,y) for y in range(G[-1]+1))==sum(g-f for g,f in zip(G,F))
    print("exponent",alpha,"columns",n,"five visits and inverse-area identity passed")
