# Nonnegative matrix witness. Integers throughout.
sites={(0,0):0,(1,0):1,(0,1):2,(1,1):3}
edges=[]
for x,y in tuple(sites):
    u=sites[x,y]
    for p in ((x+1,y),(x-1,y),(x,y+1),(x,y-1)):
        v=sites.setdefault(p,len(sites))
        edges.append(((1<<u)|(1<<v)))
assert len(sites)==12 and len(edges)==16 and len(set(edges))==12
neighbors=[]
for x in range(4096):
    neighbors.append([x^e for e in edges if (x&e) not in (0,e)])
def step(v):
    return [2*len(row)*v[i]+sum(v[k] for k in row) for i,row in enumerate(neighbors)]
# A parallel word is killed by 16I+2B. Use an extra positive shift.
def shifted(v):
    return [a+b for a,b in zip(step(v),v)]
v=[1]*4096
for _ in range(160):v=shifted(v)
u=shifted(v)
assert min(v)>0 and all(1000*a <= (17000+8*2222)*b for a,b in zip(u,v))
print('sites, rows, bond occurrences',len(sites),len(v),len(edges))
print('upper bound on average W in thousandths',max(((a-17*b)*1000+8*b-1)//(8*b) for a,b in zip(u,v)))
