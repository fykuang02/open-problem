from itertools import product,combinations
from math import prod
dims=(2,2,1)
vertices=list(product(*(range(a+1) for a in dims)))
def step(v,i):
    return tuple(a+(i==j) for j,a in enumerate(v))
edges=[(v,i) for v in vertices for i in range(3) if v[i]<dims[i]]
idx={e:1<<k for k,e in enumerate(edges)}
rules=[]
basis={}
for v in vertices:
    inc=sum(idx[w,i] for w,i in edges if step(w,i)==v)
    out=sum(idx.get((v,i),0) for i in range(3))
    for i,j in combinations(range(3),2):
        if v[i]==dims[i] or v[j]==dims[j]: continue
        pair=idx[v,i]+idx[v,j]
        f=pair+idx[step(v,i),j]+idx[step(v,j),i]
        rules.append((inc+out,pair,f))
        while f:
            b=f.bit_length()
            if b not in basis:
                basis[b]=f
                break
            f^=basis[b]
assert len(basis)==len(edges)-len(vertices)+1
cycles=[0]
for f in basis.values(): cycles += [a^f for a in cycles]
height=[sum(v) for v,i in edges]
def minimum(a):
    return min(height[j] for j in range(len(edges)) if a>>j&1)
longest=0
for a in cycles:
    t=0
    while a:
        nxt=a
        for mask,pair,f in rules:
            if a&mask==pair: nxt^=f
        assert not nxt or minimum(nxt)>minimum(a)
        t+=1
        a=nxt
    longest=max(longest,t)
print("box",dims,"cycles",len(cycles),"max rounds",longest)
assert longest<=sum(dims)
