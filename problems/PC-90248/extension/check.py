"""Independent finite path search, including endpoint gaps of the shortest optimizer."""
from itertools import product, combinations
from math import comb
from heapq import heappop, heappush

def grid(m):
    edges=[]
    for i,j in product(range(m+1),repeat=2):
        a=i*(m+1)+j
        if i<m: edges.append((a,a+m+1))
        if j<m: edges.append((a,a+1))
    return edges

def gap(m,edges,sel):
    # Minimize #unmarked forward steps, then length. Score = 2m - first cost.
    target=(m+1)**2-1
    adj=[[] for _ in range(target+1)]
    best=[0]*(target+1)
    marks=set(sel)
    for a,b in edges:
        adj[a].append((b,int((a,b) not in marks)))
        adj[b].append((a,0))
        best[b]=max(best[b],best[a]+int((a,b) in marks))
    work=[(0,0,0)]
    seen=set()
    pred={}
    dist={0:(0,0)}
    while work:
        w,l,a=heappop(work)
        if a in seen:continue
        seen.add(a)
        if a==target:break
        for b,c in adj[a]:
            if (w+c,l+1)<dist.get(b,(10**6,0)):
                dist[b]=(w+c,l+1)
                pred[b]=a
                heappush(work,(w+c,l+1,b))
    seq=[]
    while a:
        p=pred[a]
        if (p,a) in marks:seq.append((divmod(p,m+1),divmod(a,m+1)))
        a=p
    seq.reverse()
    if len(seq)>=2:
        for idx in {0,len(seq)-2}:
            assert all(x<=y for x,y in zip(seq[idx][1],seq[idx+1][0]))
    return 2*m-w-best[target]

for m in [1,2,3,4]:
    edges=grid(m)
    total=positive=0
    for k in range(5 if m!=2 else len(edges)+1):
        for s in combinations(edges,k):
            g=gap(m,edges,s)
            assert 0<=g and (k>=4 or not g)
            if k==4:
                assert g<=1
                positive+=g
            total+=1
    assert positive==2*m*(comb(m+2,4)+2*comb(m+1,4)+comb(m,4))
    print("side",m,"configurations",total,"positive four-mark patterns",positive)
for d in range(3,100):
    for l in range(2*d,4*d+1):
        assert d<=l//2<=2*d and d<=(l+1)//2<=2*d
print("unequal bisections checked")
