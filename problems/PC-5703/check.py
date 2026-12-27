"""Enumerate doublets, the pair coupling, and graphical residual lists."""
from itertools import combinations, product
from collections import Counter

base = [(i,j) for i,j in combinations(range(8),2)
        if not (i%2==0 and j==i+1)]
bridge = (0,2)
joined = [e for e in base if e!=bridge]
joined += [(8+i,8+j) for i,j in joined] + [(0,8),(2,10)]
for n,edges in ((8,base),(16,joined)):
    assert Counter(i for e in edges for i in e)=={i:6 for i in range(n)}
    tau = [1 if i%2==0 else -1 for i in range(n)]
    best = {}
    for s in product((-1,1),repeat=n):
        energy = -sum(10*tau[i]*tau[j]*s[i]*s[j] for i,j in edges)-sum(s)
        key=(s[0],s[n//2])
        if key not in best or energy < best[key][0]:
            best[key]=[energy,1]
        elif energy == best[key][0]:
            best[key][1]+=1
    ground = min(v[0] for v in best.values())
    count = sum(v[1] for v in best.values() if v[0]==ground)
    J = sum(-i*j*val[0] for (i,j),val in best.items())/4
    assert count==2 and J!=0
    print("sites",n,"bonds",len(edges),"minimizers",count,"effective J",J)
tested=0
for extra in product(range(7),repeat=4):
    seq = sorted([6]*7+list(extra), reverse=True)
    if sum(seq)%2:
        continue
    for k in range(1,len(seq)+1):
        assert sum(seq[:k])<=k*(k-1)+sum(min(k,z) for z in seq[k:])
    tested+=1
print("residual lists checked",tested)
