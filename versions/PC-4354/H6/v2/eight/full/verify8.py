"""Exact dual certificate on the joint eight sites of an adjacent pair of stars.

This checker needs only the Python standard library, the applied data file,
s3.py and the previous six- and four-site code in the parent directory.
"""
import sys
from pathlib import Path
from math import lcm
from collections import Counter
from functools import lru_cache
from types import SimpleNamespace
from s3 import (N,SIZES,BASIS,WEIGHT,R_DEN,RT,require,matrices,sectors,add,mul)
from walk_local import old

def transform(x,perm):
    def spin(m):
        inds=[perm[i] for i in range(3) if (m>>i)&1]
        return sum(1<<i for i in inds),(-1)**sum(i>j for k,i in enumerate(inds) for j in inds[k+1:])
    out={}
    for (i,j),v in x.items():
        a,s=spin(i)
        b,t=spin(j)
        out[a,b]=v*s*t
    return out

def dot(a,b):return sum(t*b.get(x,0) for x,t in a.items())

def check_basis():
    swap=(1,0,2)
    rot=(1,2,0)
    back=(2,0,1)
    cols=[]
    for key,x in BASIS.items():
        r,i,u,d=key
        a,b=SIZES[r,i]
        require(all(h.bit_count()==a+u and k.bit_count()==b+d for h,k in x))
        require(dot(x,x)==N[key]>0)
        s=-1 if r==1 else 1
        require(transform(x,swap)==add((s,x)))
        cols.append(x)
        if r!=2:
            require(transform(x,rot)==x)
        else:
            f,g=transform(x,rot),transform(x,back)
            require(not add((1,x),(1,f),(1,g)))
            y=add((1,f),(-1,g))
            require(transform(y,swap)==add((-1,y)))
            require(dot(y,y)==3*dot(x,x))
            cols.append(y)
        # Check the exact representation of 2 R_DEN sum Q_jup Q_jdn.
        rx=add(*[(int(t*R_DEN),BASIS[r,l,p,q]) for l,p,q,t in RT[r][i,u,d]])
        require(rx=={(h,k):2*R_DEN*(3-2*(h^k).bit_count())*t for (h,k),t in x.items()})
    require(len(cols)==64 and all(not dot(x,y) for i,x in enumerate(cols) for y in cols[i+1:]))
    print('Exact leaf decomposition verified:',len(BASIS),'retained columns spanning',len(cols),'states with multiplicities.',flush=True)

def comm(A,B):return add((1,mul(A,B)),(-1,mul(B,A)))
def denom(w):return (2**len(w))*(R_DEN**(w.count('R')+w.count('V')))
def validate(d):
    require(len(d.WORDS)==len(d.C) and len(d.SKEW)==len(d.SC))
    require(all(type(t) is int for t in [*d.C,*d.SC,d.BOUND8,d.DRESSED,d.MIXED,d.T]))
    require(all(1<=len(w)<=4 and (set(w)<=set('KHQXRV') or
            set(w)<=set('KQVY') and w.count('Y')==1) for w in d.WORDS))
    require(all(1<=len(w)<=4 and (set(w)<=set('KHQX') or
            set(w)<=set('KQV') and 'V' in w) for w in d.SKEW))
    return lcm(32*R_DEN**2,*[denom(w) for w in d.WORDS],*[3*denom(w) for w in d.SKEW])

def oriented(g,h,d,factor):
    # Before the Hermitian part. Each orientation has weight 1/2.
    @lru_cache(None)
    def word(w):
        if len(w)==1:return g[w]
        return mul(g[w[0]],word(w[1:]))
    terms=[(-c*(factor//denom(w)),word(w)) for c,w in zip(d.C,d.WORDS) if c]
    for G,flag in [('G',False),('G2',True)]:
        skew=add(*[(c*(factor//(3*denom(w))),word(w)) for c,w in zip(d.SC,d.SKEW) if c and ('V' in w)==flag])
        if skew:terms.append((1,comm(g[G],skew)))
    if d.T:terms.append((-2*d.T*factor,g['diff']))
    if d.MIXED:
        # M=O1+O1† - [R_a,O2-O2†]/2, where g[R] = 2 R_DEN R_a
        terms.append((-2*d.MIXED*factor,g['O1']))
        terms.append((d.MIXED*(factor//(2*R_DEN)),comm(g['R'],g['O2'])))
    if d.DRESSED:
        # J = 4 B(U_a,U_b), dressed operator = -[V_a,[V_b,J]]/8.
        J=add((4,g['K']),(1,g['Y']))
        terms.append((d.DRESSED*(factor//(32*R_DEN**2)),comm(g['V'],comm(h['V'],J))))
    word.cache_clear()
    return add(*terms)

def residue(key,labels,norms,d,factor):
    pair=matrices(key,labels)
    m=len(labels)
    A=[[0]*m for _ in range(m)]
    for i,t in enumerate(norms):A[i][i]=4*factor*d.BOUND8*t
    for k in range(2):
        for (i,j),t in oriented(pair[k],pair[1-k],d,factor).items():
            h=norms[i]*t
            A[i][j]+=h
            A[j][i]+=h
    return A

def canonical(key):
    i,j,a,b=key
    if i+j>8:i,j=8-i,8-j
    return max(i,j),min(i,j),min(a,b),max(a,b)

def check(d,all_sectors=False):
    check_basis()
    factor=validate(d)
    sizes=Counter()
    seen={}
    for key,labels,norms in sectors():
        leader=key if all_sectors else canonical(key)
        count=len(labels)
        if leader in sizes:require(sizes[leader]==count)
        sizes[leader]=count
        seen[key]=count
    dim=sum(WEIGHT[a]*WEIGHT[b]*t for (i,j,a,b),t in seen.items())
    require(dim==65536)
    n=pivots=0
    for key,labels,norms in sectors():
        if key not in sizes:continue
        A=residue(key,labels,norms,d,factor)
        old.check_block(A,key)
        n+=1
        pivots+=len(A)
    require(n==len(sizes) and pivots==sum(sizes.values()))
    print('Eight-site positive residual verified.',n,'sector representatives,',pivots,'integer pivots,',
          len(seen),'spin/irrep sectors,',dim,'physical states. Largest block',max(sizes.values()),flush=True)

def baseline():
    import walk_data as w
    return SimpleNamespace(WORDS=w.WORDS,C=w.C,SKEW=w.SKEW,SC=w.SC,T=w.T,
                           BOUND8=w.BOUND4,DRESSED=0,MIXED=0)

if __name__=='__main__':
    if '--baseline' in sys.argv:
        d=baseline()
    else:
        sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
        import full_data as d
    check(d,'--all' in sys.argv)
