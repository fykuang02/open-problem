"""Exhaust the deterministic rank bound on finite ordered partial maps."""
from itertools import product

n=6
count=intervals=misses=0
for steps in product((None,0,1,2,3),repeat=n):
    pairs=[(i,i+a) for i,a in enumerate(steps) if a is not None]
    if any(x[1]>y[1] for x,y in zip(pairs,pairs[1:])):
        continue
    count+=1
    first={}
    for i,v in pairs:
        first.setdefault(v,i)
    for l in range(n):
        for r in range(l,n):
            hits={v for i,v in pairs if l<=i<=r}
            marked={v for v,i in first.items() if l<=i<=r}
            assert marked<=hits
            missing=hits-marked
            assert len(missing)<=1
            if missing:
                assert missing=={min(hits)}
                misses+=1
            intervals+=1
print("partial maps",count,"interval tests",intervals)
print("intervals needing the one-endpoint allowance",misses)
