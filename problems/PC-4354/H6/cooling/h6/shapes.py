"""Identify support shapes of the residual. No certified bound uses floating output from this file."""
from cluster import *
from collections import defaultdict
@lru_cache(maxsize=8192)
def shape(s):
    def tr(g):
        a,b,c,d=g
        v=[(a*x+b*y,c*x+d*y) for x,y in s]
        mx=min(x for x,y in v);my=min(y for x,y in v)
        return tuple(sorted((x-mx,y-my) for x,y in v))
    return min(map(tr,cf.D4))
def classify(o):
    out=defaultdict(float)
    for i in np.flatnonzero(o):
        if i==0:continue
        P,Q=cf.mons[i];s=tuple(sorted(set(((x>>8)-64,((x>>1)&127)-64) for x in P+Q)))
        if embeddings(s,box) or embeddings(s,line):continue
        out[shape(s)]+=abs(o[i])
    print(len(out),sum(out.values()),sorted((n,sum(v for k,v in out.items() if len(k)==n)) for n in {len(s) for s in out}))
    for s,v in sorted(out.items(),key=lambda r:-r[1])[:20]:print(s,float(v))
