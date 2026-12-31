# Finite reservation test with rate one and unit jumps on four killed sites.
# Positive state entries are active counts, -1 denotes a sleeper.
from fractions import Fraction as Q
from collections import defaultdict
def law(start, stop, width):
    d={start:Q(1)}
    for _ in range(width):
        u=defaultdict(Q)
        for a,p in d.items():
            if stop(a):
                u[a]+=p
                continue
            i=next(j for j,x in enumerate(a) if x>(1 if excess else 0))
            if a[i]==1:
                v=list(a)
                v[i]=-1
                u[tuple(v)]+=p/2
            for j in [i-1,i+1]:
                v=list(a)
                v[i]-=1
                if 0<=j<len(v):v[j]=abs(v[j])+1
                u[tuple(v)]+=p/(4 if a[i]==1 else 2)
        d=u
    return d
for start in [(0,5,0,0),(0,6,0,0)]:
    excess=True
    z=law(start,lambda a:max(a)<=1,40)
    upper=sum(p for a,p in z.items() if min(a[1:3])>0 or max(a)>1)
    excess=False
    z=law(start,lambda a:max(a)<=0,40)
    lower=sum(p for a,p in z.items() if max(a)<=0 and a[1:3]==(-1,-1))
    # two separate adjacent single-site targets, each isolated full with prob 1/2
    assert lower>upper/4
    print(sum(start),'particles. lower on actual full',round(float(lower),6),
          'upper on reservation bound',round(float(upper/4),6))
