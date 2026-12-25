"""Exact eight-site state moments in [WORDS, SKEW, T, DRESSED, MIXED] order."""
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
from operator import index
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
sys.path.insert(0,str(HERE))
from full_data import WORDS,SKEW
from s3 import R_DEN,matrices,sectors,require
from verify8 import denom

def mul(A,v):
    out=[0]*len(v)
    for (i,j),t in A.items():out[i]+=t*v[j]
    return out

def dot(u,v):return sum(x*y for x,y in zip(u,v))

def orientation(g,h,n,v,normalizer):
    """Expectations using the exact diagonal Gram matrix diag(n)."""
    def dual(x):return [a*b for a,b in zip(n,x)]
    dv=dual(v)
    @lru_cache(None)
    def word(w):
        if not w:return v
        return mul(g[w[0]],word(w[1:]))
    def f(z,scale=1):return Fraction(z,normalizer*scale)
    out=[f(dot(dv,word(w)),denom(w)) for w in WORDS]
    # -[G,A(w)] has quadratic form (Gv,(reverse(w)-w)v).
    G={k:dual(mul(g[k],v)) for k in ['G','G2']}
    for w in SKEW:
        dg=G['G2' if 'V' in w else 'G']
        out.append(f(dot(dg,word(w[::-1]))-dot(dg,word(w)),3*denom(w)))
    out.append(f(2*dot(dv,mul(g['diff'],v))))
    def J(x):
        return [4*a+b for a,b in zip(mul(g['K'],x),mul(g['Y'],x))]
    va=word('V')
    vb=mul(h['V'],v)
    # Dressed = -[V_a,[V_b,J]]/8 with V generators scaled by 2*R_DEN.
    out.append(f(dot(dual(va),J(vb))-dot(dual(mul(g['V'],vb)),J(v)),16*R_DEN**2))
    rv=word('R')
    mixed=4*R_DEN*dot(dv,mul(g['O1'],v))
    mixed-=dot(dual(rv),mul(g['O2'],v))-dot(dv,mul(g['O2'],rv))
    out.append(f(mixed,2*R_DEN))
    word.cache_clear()
    return out

def eval8(vectors):
    """Each input is (sector_key, real integer coefficients in s3.sectors order).

    Return one list of Fractions per input, preserving order. Each expectation
    is for the normalized pure state and the two orientations averaged.
    """
    groups={}
    for i,(key,coeffs) in enumerate(vectors):
        groups.setdefault(tuple(key),[]).append((i,[index(c) for c in coeffs]))
    results=[None]*sum(map(len,groups.values()))
    for key,labels,n in sectors():
        if key not in groups:continue
        g,h=matrices(key,labels)
        for i,v in groups.pop(key):
            require(len(v)==len(n))
            norm=sum(s*x*x for s,x in zip(n,v))
            require(norm>0)
            a=orientation(g,h,n,v,2*norm)
            b=orientation(h,g,n,v,2*norm)
            results[i]=[x+y for x,y in zip(a,b)]
    require(not groups)
    return results

if __name__=='__main__':
    # Compare the exact moment pairing with a separately assembled residual.
    from verify8 import residue,validate
    import full_data as d
    import random
    rng=random.Random(123)
    c=[*d.C,*d.SC,d.T,d.DRESSED,d.MIXED]
    f=validate(d)
    for key,labels,n in sectors():
        if key not in [(0,0,0,0),(2,2,0,2),(4,3,1,2),(4,4,2,2)]:continue
        v=[rng.randrange(1,2**33)-2**32 for _ in n]
        m=eval8([(key,v)])[0]
        A=residue(key,labels,n,d,f)
        value=dot(v,[dot(row,v) for row in A])
        norm=sum(s*x*x for s,x in zip(n,v))
        require(len(c)==len(m) and value==4*f*norm*(d.BOUND8-dot(c,m)))
        print('Exact moment pairing passed',key,len(n),'dimensions',len(m),'moments.',flush=True)
