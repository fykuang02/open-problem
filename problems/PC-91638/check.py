"""Exact finite checks of support via cochain ranks."""
from fractions import Fraction as F

def rank(cols):
    pivots = {}
    for col in cols:
        while col:
            row = min(col)
            if row not in pivots:
                pivots[row] = {a:F(v,col[row]) for a,v in col.items()}
                break
            k = col[row]
            for a,v in pivots[row].items():
                t = col.get(a,0)-k*v
                if t: col[a]=t
                else: col.pop(a,None)
    return len(pivots)

def apply(x,ops):
    s = 1
    for a,create in ops:
        if bool(x>>a&1)==create:
            return 0,0
        if (x & ((1<<a)-1)).bit_count()%2:
            s=-s
        x ^= 1<<a
    return x,s

def run(k,extra,t,b):
    terms=[]
    for i in range(k):
        left,right=2*i,2*i+2
        if i%2:left,right=right,left
        terms.append((1,[(left,False),(right,True),(2*i+1,True)]))
    m=2*k+1
    if b: terms.append((1,[(2,True)]))
    if extra:
        terms.extend([(1,[(m+1,False),(m+1,True),(m,True)]),(t,[(m,True)])])
        m+=2
    cols=[[] for _ in range(m+1)]
    for x in range(1<<m):
        col={}
        for v,ops in terms:
            y,s=apply(x,ops)
            col[y]=col.get(y,0)+s*v
        cols[x.bit_count()].append({i:z for i,z in col.items() if z})
    rr=[rank(c) for c in cols]+[0]
    for r in range(m+1):
        yes=len(cols[r])>rr[r-1]+rr[r]
        occ=[-t] if extra else [0]
        pred=not b and any(j in (0,1) and 0<=r-j<=2*k+1+int(extra) for j in occ)
        assert yes==pred,(k,extra,t,b,r)
    return m+1

print("sector checks",sum(run(k,e,t,b) for k in (1,2,3) for e,t in [(False,0),(True,-1),(True,0),(True,1)] for b in (0,1)))
