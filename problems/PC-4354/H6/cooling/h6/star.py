"""Embed short CAR words in the five-site star and average over admissible locations."""
from rebuild import *
from functools import lru_cache
sites=((0,0),(1,0),(0,1),(-1,0),(0,-1))
states=sorted(range(1024),key=lambda x:((x&341).bit_count(),(x&682).bit_count()))
pieces=[sum(1 for x in states if ((x&341).bit_count(),(x&682).bit_count())==(i,j)) for i in range(6) for j in range(6)]
index={x:i for i,x in enumerate(states)}
@lru_cache(maxsize=None)
def lifts(m):
    P,Q=m
    if not P: return [((),())]
    out=[]
    for g in range(8):
        qs=[cf.rot(o,g) for o in P+Q]
        xx=[((o>>8)-64,((o>>1)&127)-64) for o in qs]
        for x,y in sites:
            v=[(x+a-xx[0][0],y+b-xx[0][1]) for a,b in xx]
            if all(w in sites for w in v):
                v=[sites.index(w)*2+(o&1) for w,o in zip(v,qs)]
                out.append((tuple(v[:len(P)]),tuple(v[len(P):])))
    return out
@lru_cache(maxsize=None)
def entries(m):
    out={}
    L=lifts(m)
    if not L or 80%len(L): return ()
    for P,Q in L:
        for j,x in enumerate(states):
            state=x;v=80//len(L)
            for a in reversed(Q):
                if not (state>>a)&1: v=0; break
                if (state&((1<<a)-1)).bit_count()%2: v=-v
                state^=1<<a
            if not v: continue
            for a in reversed(P):
                if (state>>a)&1: v=0; break
                if (state&((1<<a)-1)).bit_count()%2: v=-v
                state^=1<<a
            if not v:continue
            i=index[state]
            out[i,j]=out.get((i,j),0)+v
            out[j,i]=out.get((j,i),0)+v
    if not out:return ()
    return tuple(np.array(v,dtype=np.int64) for v in zip(*[(i,j,w) for (i,j),w in out.items()]))
def matrices(mats):
    for st,n in zip(np.cumsum([0]+pieces),pieces):
        yield mats[st:st+n,st:st+n]
def maxeig(X):
    M=np.zeros((1024,1024))
    for i in np.flatnonzero(X):
        if abs(X[i])<1e-10: continue
        I,J,V=entries(cf.mons[i])
        M[I,J]+=X[i]*V/160
    assert sum(np.count_nonzero(p) for p in matrices(M))==np.count_nonzero(M)
    return max(np.linalg.eigvalsh(p)[-1] for p in matrices(M))
if __name__=='__main__':
    from weigh import *
    L=small();y=transform(L,.35,.022)
    for z in sorted((root/'upstream'/'cert'/'c').glob('*.npz')):
        sl=slope(np.load(z))
        h,g,a,c=bound(L,sl,y)
        print(z.name,h,g,maxeig(a),maxeig(diag(L,np.load(z))[-1]))
