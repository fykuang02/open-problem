"""Exact Gram test for the two-hole reduction and a mixed-tail diagnostic."""
from fractions import Fraction as F
from decimal import Decimal as D, getcontext
from itertools import combinations
from math import isqrt

T=[None,F(1)]
for n in range(2,90):
    T.append(sum(T[i]*T[n-i] for i in range(1,n))/(2*n-1))

def F2(l,r):
    return T[l+1]*T[r+1]/T[l+r+2]

def root(v):
    a,b=isqrt(v.numerator),isqrt(v.denominator)
    assert a*a==v.numerator and b*b==v.denominator
    return F(a,b)

for M in range(2,14):
    # weights W2 squared. Every adjacent pair unlocks an even addition.
    pairs=list(combinations(range(M),2))
    w={p:2*F2(p[1]-p[0]-1,M-(p[1]-p[0])-1) for p in pairs}
    assert sum(w.values())==M*(2*M-1)
    if M==2:
        assert F2(0,0)==3
        print("M=2 base normalization OK")
        continue
    rows={p:F(0) for p in pairs}
    adj={p:set() for p in pairs}
    for p in pairs:
        if (p[1]-p[0]) in (1,M-1):
            rows[p]+=F2(0,0)
    for triple in combinations(range(M),3):
        f={}
        for j in triple:
            p=tuple(i for i in triple if i!=j)
            l=min((j-i)%M for i in p)-1
            r=min((i-j)%M for i in p)-1
            assert l+r<=M-3
            f[p]=F2(l,r)
        for i,x in f.items():
            for j,y in f.items():
                rows[i]+=root(x*y*w[j]/w[i])
                adj[i].add(j)
    reach={pairs[0]}
    for _ in range(len(pairs)):
        reach |= set.union(*(adj[i] for i in reach))
    assert len(reach)==len(pairs)
    assert set(rows.values())=={3*(2*M-2)}
    print("M",M,"connected vertices",len(reach),"exact Gram row sum",rows[pairs[0]])
getcontext().prec=120
def weight(l,r):
    v=F2(l,r)
    return (D(v.numerator)/D(v.denominator)).sqrt()

def diff(l,r):
    return weight(l,r)-weight(l-1,r)-weight(l,r-1)+weight(l-1,r-1)
target=-D(2).sqrt()/4*(D(8)/9)**2
for k in (12,24,48,72):
    err=max(abs(diff(l,k-l)*9**k-target) for l in range(k//4,3*k//4+1))
    print("degree",k,"max scaled mixed error %.5e" % err)
assert err<D("1e-6")
