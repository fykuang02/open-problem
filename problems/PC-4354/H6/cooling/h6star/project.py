"""Exact averaged spin-0,1 projection of each normally ordered residual on its own support."""
from cornerstats import *
from collections import defaultdict
from functools import lru_cache
from fractions import Fraction as F
from itertools import combinations
from math import lcm,comb
from cluster import frame
import numpy as np
from numba import njit
from time import perf_counter


# Each spin is represented by adjacent up/down orbital indices 2i and 2i+1.
# Pair up-flips of creation/down-flips of annihilation with opposite flips.
def req(t):
    if not t:raise ArithmeticError('projection')
E=0x5555
D=1<<52
def weight(h,m):
    return F(4*h+2-6*m,(h+2)*(h+1)*comb(h,m))
DE=lcm(*(weight(h,m).denominator for h in range(7) for m in range(h+1)))
def variants(p,q):
    # p,q are special masks marking single occupations in each half.
    sides=[[],[]]
    for mode,mask in enumerate((p,q)):
        while mask:
            b=mask&-mask;mask-=b
            bit=b.bit_length()-1
            sides[mode^(bit&1)].append((((b if bit%2==0 else b>>1)*3)<<(mode*12),1-2*(bit&1)))
    h=len(sides[0]);req(h==len(sides[1]) and h<=6)
    for m in range(h+1):
        u=weight(h,m)*DE
        req(u.denominator==1)
        if not u:continue
        parts=[]
        for side in sides:
            combos=[]
            for c in combinations(side,m):
                v=1;r=0
                for a,b in c:v*=b;r^=a
                combos.append((r,v))
            parts.append(combos)
        for a,v in parts[0]:
            for b,w in parts[1]:yield a^b,u.numerator*v*w
@lru_cache(maxsize=10000)
def flips(p,q):
    return tuple(variants(p,q))
def singlebits(p):
    both=p&(p>>1)&E
    return p^(3*both)
def expansion(co):
    out=defaultdict(int)
    for key,w in co.items():
        if not w:continue
        for mask,h in flips(singlebits(key&4095),singlebits(key>>12)):
            out[key^mask]+=h*w
    return out
def encode(p,d):
    z=0;r=1
    for x in p:
        a=d[(x>>8)-64,((x>>1)&127)-64]+(x&1)
        if (z>>a).bit_count()&1:r=-r
        req((z>>a)&1==0)
        z|=1<<a
    return z,r
def coeffs(site,rows,one,project=True):
    mx=lcm(*set(len(embeddings(tuple(sorted(set(((a>>8)-64,((a>>1)&127)-64) for a in P+Q))),site)) for (P,Q),n in rows))
    req(mx>0)
    M=defaultdict(int)
    for (P,Q),w in rows:
        opts=embeddings(tuple(sorted(set(((a>>8)-64,((a>>1)&127)-64) for a in P+Q))),site)
        req(len(P)==len(Q) and len(opts)>0 and mx%len(opts)==0)
        z=w*(mx//len(opts))
        for d in opts:
            i,x=encode(P,d)
            j,y=encode(Q,d)
            M[i+(j<<12)]+=x*y*z
    if project:
        M=expansion(M);mx*=DE
    # Combine a word and its adjoint before rounding.
    co=defaultdict(int)
    for key,w in M.items():
        p,q=key&4095,key>>12
        co[min(p,q),max(p,q)]+=w
    err=0;lst=[];total=0
    unit=mx*one
    for (p,q),w in co.items():
        v=((2*w*D+unit)//(2*unit))
        err+=abs(w*D-unit*v)
        if v:lst.append((p,q,v))
        total+=abs(v)
    req(total*2<2**60)
    return np.array(lst,dtype=np.int64).reshape(-1,3),F(err,D*unit),total
@njit(cache=True)
def parity(x):
    out=1
    while x:
        x=x&(x-1)
        out=-out
    return out
@njit(cache=True)
def fill(co,idx,starts,sizes,sector,offsets,n):
    matrix=np.zeros(offsets[-1],np.int64)
    for p,q,v in co:
        # Act in the prescribed word order. Internally copied sign formulas
        # are cross-checked separately with direct bit transitions.
        k=0;m=p
        while m:
            k+=1;m=m&(m-1)
        if (k*(k-1)//2)&1:v=-v
        z=p^q;mask=0
        while z:
            t=z&(-z);mask^=t-1;z-=t
        bits=((1<<n)-1)^(p|q);u=bits
        while True:
            i=idx[u|p];j=idx[u|q]
            b=sector[i]
            if sector[j]!=b:raise ArithmeticError('spin')
            a=i-starts[b];c=j-starts[b]
            h=parity(u&mask)*v
            matrix[offsets[b]+a*sizes[b]+c]+=h
            matrix[offsets[b]+c*sizes[b]+a]+=h
            if u==0:break
            u=(u-1)&bits
    return matrix
def blocks(site,co):
    idx,sizes=frame(site)
    starts=np.cumsum(np.r_[0,sizes[:-1]]).astype(np.int64)
    sector=np.repeat(np.arange(len(sizes)),sizes).astype(np.int64)
    ofs=np.cumsum(np.r_[0,sizes*sizes]).astype(np.int64)
    out=fill(co,idx,starts,sizes,sector,ofs,2*len(site))
    for a,b,n in zip(ofs,ofs[1:],sizes):
        h=out[a:b].reshape(n,n)
        req(np.array_equal(h,h.T))
        yield h
def rowbound(M):
    # exact weighted row sum of the absolute off-diagonal
    R=np.abs(M)
    np.fill_diagonal(R,0)
    diag=np.diag(M)
    U=int(np.max(R.sum(1)+abs(diag)))
    if U==0:return 0
    v=np.full(len(diag),max(1,min(10**6,2**59//U)),np.int64)
    vmax=int(v[0])
    req(U*vmax<2**62)
    best=(diag+R.sum(1)).max()
    R1=R.astype(float)/U
    R1[np.diag_indices_from(R1)]=1+diag.astype(float)/U
    for _ in range(8):
        w=R1@v
        if max(w)<=0:break
        v=np.maximum(1,np.rint(w*(vmax/max(w))).astype(np.int64))
        req(max(v)<=vmax)
    return int(min(best,(diag+(R@v+v-1)//v).max()))
def eigen(M):
    g=2*D
    v=1<<27
    scaled=M.astype(float)/g
    w,U=np.linalg.eigh(scaled)
    y=np.rint((U*np.sqrt(np.maximum(0,w[-1]+1e-12-w)))*v).astype(np.int64)
    m=max(abs(int(y.min())),abs(int(y.max())))
    req(m*m*len(y)<2**61)
    r=M*(v*v//g)+y@y.T
    req(int(np.max(abs(r)))*len(r)<2**62)
    return F(int((abs(r).sum(1)+np.diag(r)-abs(np.diag(r))).max()),v*v)
def groupbound(site,rows,one,strict=False):
    co,err,total=coeffs(site,rows,one)
    data=[]
    for mat in blocks(site,co):
        if not np.any(mat):continue
        cap=F(rowbound(mat),2*D)
        if strict or len(mat)<=26:
            cap=min(cap,eigen(mat))
        data.append(cap)
    return max([F(0),*data])+err,len(co),err
def solve(j,paired=False):
    t0=perf_counter()
    g,one,vac=group(j)
    req(all(2<=len(site)<=6 for site in g))
    out=defaultdict(F)
    err=F(0);cnt=0
    if paired:
        from pairs import pair_bound
        out[2]=pair_bound(g,one,2)
    for k in range(3 if paired else 2,7):
        top=[]
        for site,rows in g.items():
            if len(site)!=k:continue
            val,z,e=groupbound(site,rows,one,k<=4 or site in (line,box))
            out[k]+=val;err+=e;cnt+=z
            top.append((val,site))
        print('cell',j,k,len(top),'size',cnt,'micro',float(10**6*out[k]),'round',float(err),'time',int(perf_counter()-t0),'leaders',[(round(1e6*float(val),4),site) for val,site in sorted(top,reverse=True)[:3]],flush=True)
    total=sum(out.values())+F(vac,one)
    b=(total*10**13).__ceil__()
    print(j,'upper',b, '/10^13',float(total),'combined',sum(out.values())*10**6>0,flush=True)
    return b
if __name__=='__main__':

    for j in [5,4]:solve(j)
