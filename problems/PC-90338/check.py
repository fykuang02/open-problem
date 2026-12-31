from collections import Counter
from itertools import product

M, W = 17, 2
steps = (-2,-1,1,2)
def walks(k):
    for seq in product(steps,repeat=k):
        v = 0
        currents = Counter()
        reach = 0
        for d in seq:
            u = (v+d)%M
            currents[min(u,v),max(u,v)] += 1 if u>v else -1
            v = u
            reach = max(reach,min(v,M-v))
        yield (v,tuple(sorted((e,x) for e,x in currents.items() if x))),reach

for k in (1,3,5,7):
    data = list(walks(k))
    for r in (2,3,4):
        allpaths=Counter(p for p,_ in data)
        kept=Counter(p for p,h in data if h<=r)
        gone=Counter(p for p,h in data if h>r)
        error=sum(t*t for t in gone.values())
        excess=sum(t*t for t in allpaths.values())-sum(t*t for t in kept.values())
        assert error<=excess
        if k<=3:
            assert excess==sum(1 for (v,c),h in walks(2*k) if not v and not c and h>r)
        print(k,r,"omitted pair count",error,"trace excess",excess)
assert error>0 and excess>error
