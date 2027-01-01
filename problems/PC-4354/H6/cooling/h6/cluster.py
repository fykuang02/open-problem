"""Finite residual operator estimate on a rectangle or line of at most six sites."""
from rebuild import *
from fractions import Fraction as F
import math
from functools import lru_cache
box=tuple((i,j) for i in range(3) for j in range(2))
line=tuple((i,0) for i in range(6))
G=1<<51
V=1<<27
def span(m):
    p,q=m
    return tuple(sorted((max((o>>8)-64 for o in p+q),max(((o>>1)&127)-64 for o in p+q))))
@lru_cache(maxsize=256)
def frame(site):
    l=2*len(site)
    key=lambda x:((x&0x5555).bit_count(),(x&0xaaaa).bit_count())
    states=sorted(range(1<<l),key=key)
    index=np.zeros(1<<l,np.int64)
    index[states]=np.arange(len(states))
    count=np.zeros((len(site)+1,len(site)+1),np.int64)
    for x in states:count[key(x)]+=1
    return index,count.flatten()
@lru_cache(maxsize=4096)
def bases(s):
    a=[0]
    while s:
        x=s&(-s);a+=[t+x for t in a];s-=x
    return np.array(a,np.int64)
@lru_cache(maxsize=2)
def sign(n):return np.array([1-2*(x.bit_count()%2) for x in range(1<<n)],np.int64)
@lru_cache(maxsize=10000)
def embeddings(support,site):
    out=[]
    for a,b,c,d in cf.D4:
        xx=[(a*x+b*y,c*x+d*y) for x,y in support]
        for i,j in site:
            pos=[(i+x-xx[0][0],j+y-xx[0][1]) for x,y in xx]
            if all(v in site for v in pos):
                out.append({x:2*site.index(y) for x,y in zip(support,pos)})
    return out
def option(m,site):
    A,B=m
    src=tuple(sorted(set(((o>>8)-64,((o>>1)&127)-64) for o in A+B)))
    return embeddings(src,site)
def estimate(site,rows,one,both=False,rowonly=False):
    # rows: signed coefficients for the compressed representative Hermitian part
    idx,sizes=frame(site)
    l=2*len(site)
    signs=sign(l)
    matrix=np.zeros((1<<l,1<<l),np.int64)
    err=0;tot=0
    for m,n in rows:
        P,Q=m
        variants=option(m,site);assert variants
        k=len(variants)
        w=round(F(int(n)*G,2*one*k))
        err+=abs(int(n)*G-2*w*one*k)
        tot+=abs(w)*2*k
        if not w:continue
        assert tot<2**61
        base=-1 if len(P)*(len(P)-1)//2%2 else 1
        for var in variants:
            def remap(U):
                A,s=cf.srt(var[(o>>8)-64,((o>>1)&127)-64]+(o&1) for o in U)
                return sum(1<<a for a in A),s
            A,x=remap(P); B,y=remap(Q)
            u=bases(((1<<l)-1)^(A|B))
            flip=A^B; mask=0
            while flip:
                f=flip&(-flip);mask^=f-1;flip-=f
            value=(base*w*x*y)*signs[u&mask]
            I=idx[u|A];J=idx[u|B]
            matrix[I,J]+=value;matrix[J,I]+=value
    assert np.array_equal(matrix,matrix.T)
    D=V*V
    assert D%G==0
    best=None
    lo=None
    nnz=0
    for a,b in zip(np.cumsum([0,*sizes.tolist()]),sizes):
        n=int(b)
        block=matrix[a:a+n,a:a+n]
        nnz+=np.count_nonzero(block)
        if not np.any(block):
            best=max(0,best or 0);lo=max(0,lo or 0);continue
        if rowonly:
            assert tot*2*n<2**62
            a0=abs(block).sum(axis=1)-abs(block.diagonal())
            r=int((a0+block.diagonal()).max())*(D//G)
            s=int((a0-block.diagonal()).max())*(D//G)
            best=r if best is None else max(r,best)
            lo=s if lo is None else max(s,lo)
            continue
        w,U=np.linalg.eigh(block.astype(float)/G)
        h=math.ceil((w[-1]+1e-11)*10**12)
        Y=np.rint(V*(U*np.sqrt((h/10**12-w).clip(min=0)))).astype(np.int64)
        assert int(np.max(abs(Y.astype(object))))**2*n<2**60
        assert tot*(D//G)<2**60
        T=block*(D//G)+(Y@Y.T)
        r=max(int(sum(abs(int(x)) for x in row)+int(row[i])-abs(int(row[i]))) for i,row in enumerate(T))
        best=r if best is None else max(r,best)
        if both:
            h=math.ceil((-w[0]+1e-11)*10**12)
            Y=np.rint(V*(U*np.sqrt((h/10**12+w).clip(min=0)))).astype(np.int64)
            assert int(np.max(abs(Y.astype(object))))**2*n<2**60
            T=(Y@Y.T)-block*(D//G)
            s=max(int(sum(abs(int(x)) for x in row)+int(row[i])-abs(int(row[i]))) for i,row in enumerate(T))
            lo=s if lo is None else max(s,lo)
    assert nnz==np.count_nonzero(matrix)
    if both:return F(best,D)+F(err,G*one),F(lo,D)+F(err,G*one)
    return F(best,D)+F(err,G*one),F(err,G*one)
def apply(o,one,sites=(box,line),verbose=False):
    prev=o.copy()
    diag=0;addition=F(0)
    for site in sites:
        rows=[]
        for i in np.flatnonzero(o):
            if not i or abs(o[i])*10**12<one:continue
            m=cf.mons[i]
            if option(m,site):
                rows.append((m,-o[i]))
                o[i]=0
        if not rows:continue
        # P is a signed average.  Its positive and negative masses are 4/3 and 1/3.
        plus,err=estimate(site,rows,one)
        minus,_=estimate(site,[(m,-n) for m,n in rows],one)
        add=(4*plus+minus)/3
        if verbose:print(site,len(rows),float(sum(abs(n) for m,n in rows)/one),float(plus),float(minus),float(add),float(err),flush=True)
        addition+=add
    bias=sum((o[i]*(-1)**(len(P)*(len(P)-1)//2) for i,(P,Q) in enumerate(cf.mons) if i and P==Q),0)
    tot=sum(map(abs,o.tolist()[1:]))
    if verbose:print('tail',float(tot/one), 'shift',float(addition),flush=True)
    return F((-2*o[0]-bias)*3+5*tot,6*one)+addition
