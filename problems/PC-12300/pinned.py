"""Independent pinned finite-patch checks. No model averages are estimated."""
if not __debug__:
    raise RuntimeError("Run without -O or -OO. Checks require assertions.")
import sys
from itertools import product
from collections import defaultdict,Counter
from functools import lru_cache
if sys.argv[1:] not in ([], ["17"]):
    raise SystemExit("give no argument or 17")
power=17 if sys.argv[1:] else 4
n,m,w1,w2=2,10,(2 if power==17 else 0),13
N=m*(m+w1+w2)
# slope (power/100,133/100), intercept 29/100. Half-open, positive side below.
def level(x,y):
    return -((power*x+133*y-29)//100)
def std(x,y,z,k=1):
    a,x0=divmod(x+3*k,m*k); b,y0=divmod(y+3*k,m*k)
    return x0-3*k,y0-3*k,z+k*(w1*a+w2*b)
def proj3(u):
    x,y,z=u
    a,b=x-z,y-z
    return ((m+w2)*a-w2*b)%(3*N), ((m+w1)*b-w1*a)%(3*N)
def shift(u,i,t):
    v=list(u); v[i]+=t
    return tuple(v)
def area(u,i):
    return std(*u),i
@lru_cache(None)
def geom(f):
    u,i=f; v=shift(u,i,1); j,k=(a for a in range(3) if a!=i)
    e=[std(*shift(shift([2*b for b in v],j,t),k,s),2) for t,s in ((0,1),(1,0),(2,1),(1,2))]
    # Triangle centers (projected) in triples of lattice units
    c=[proj3(shift(shift([3*b for b in v],j,t),k,s)) for t,s in ((1,2),(2,1))]
    a=[std(*shift(shift(v,j,t),k,s)) for t,s in product((0,1),repeat=2)]
    return e,c,[(proj3(tuple(3*b for b in t)),t) for t in a]
def ground(u):
    x,y,z=std(*u)
    return z<level(x,y)
seed=set()
for x,y in product(range(-3,7),repeat=2):
    for z in range(-20,20):
        u=x,y,z
        for i in range(3):
            if ground(u)!=ground(shift(u,i,1)): seed.add((u,i))
patch=[(x,y,level(x,y)+t) for x,y in product((1,2), repeat=2) for t in (-1,0,1)]
cols=[(x,y) for x,y in product((1,2),repeat=2)]
stats=Counter()
anchor=((-1,-1,level(-1,-1)-1),2)
sheet_counts=defaultdict(Counter)
cube_edges={u:{e for j in range(3) for f in (area(u,j),area(shift(u,j,-1),j)) for e in geom(f)[0]} for u in patch}
assert all(len(a)==12 for a in cube_edges.values())
for mask in range(4096):
    F=seed.copy()
    for ix,u in enumerate(patch):
        if (mask>>ix)&1:
            for i in range(3): F^={area(u,i),area(shift(u,i,-1),i)}
    adj=defaultdict(set)
    for f in F:
        for e in geom(f)[0]: adj[e].add(f)
    I={anchor}; q=list(I)
    for f in q:
        for e in geom(f)[0]:
            for g in adj[e]:
                if g not in I: I.add(g); q.append(g)
    stats['filled any detached contour']+=I!=F
    sheet_counts[frozenset(I)][len(F)-len(I)]+=1
    cover=defaultdict(set)
    colsF=defaultdict(list)
    for f in I:
        for c in geom(f)[1]: cover[c].add(f)
        u,i=f
        if i==2: colsF[u[:2]].append(u[2]+1)
    assert len(cover)==2*N and all(len(group)%2==1 for group in cover.values())
    E=len(I)-N
    assert E>=0 and E%2==0 and sum(len(group)-1 for group in cover.values())==2*E
    erase={f for group in cover.values() if len(group)>1 for f in group}
    assert len(erase)<=3*E
    bad={a for f in erase for a,t in geom(f)[2]}
    lifts={}
    for f in I-erase:
        for a,t in geom(f)[2]:
            if a not in bad: assert lifts.setdefault(a,t)==t
    assert len(lifts)+len(bad)==N
    hit=set()
    for x in cols:
        if len(colsF[x])!=1:
            stats['overhangs']+=1
            continue
        v=(*x,colsF[x][0]); a=proj3([3*b for b in v])
        if a in bad: continue
        assert a not in hit and lifts[a]==v
        hit.add(a)
        stats['regular physical columns']+=1
    stats['pinned configurations']+=1
    stats['seam overcount']+=len(seed)>N
    stats['sheet faces']+=len(I)
for I,count in sheet_counts.items():
    occupied={e for f in I for e in geom(f)[0]}
    incompatible=sum(bool(a&occupied) for a in cube_edges.values())
    assert count[0]==1
    assert count[6]==len(patch)-incompatible
    assert all(j in (0,6) or j>=10 for j in count)
    stats['exact pinned leading coefficients']+=1
assert len(seed)-N == (0 if power==17 else 6)
assert stats['filled any detached contour']>0 and len(sheet_counts)==4060
print(stats,'N',N,'Aground with collar',len(seed))
