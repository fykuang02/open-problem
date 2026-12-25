"""Exact translation-class Pauli coefficients in units of 1/8."""
from collections import Counter
from fractions import Fraction as F

def eps(a,b):
    return 1 if (b-a)%3==1 else -1

def cross(i,j,k):
    a,b=(k+1)%3,(k+2)%3
    yield 1,{i:a,j:b}
    yield -1,{i:b,j:a}

def word(d):
    m=min(d)
    return tuple(sorted((j-m,s) for j,s in d.items()))

def D(length,r):
    # i[S_i.S_j, (S_0 x S_r)^z]. Equal or disjoint strings commute.
    result=Counter()
    for c,P in cross(0,r,2):
        for i in {0,-length,r,r-length}:
            for a in range(3):
                h={i:a,i+length:a}
                diff=[j for j in h if j in P and P[j]!=a]
                if len(diff)!=1: continue
                j=diff[0]
                Q={k:b for k,b in P.items() if k not in h}
                Q.update({k:b for k,b in h.items() if k not in P})
                Q[j]=3-a-P[j]
                result[word(Q)]-=c*eps(a,P[j])
    return result

def flux(length,r):
    z=Counter()
    for k in (0,1):
        for u in range(length):
            for c,P in cross(-u,length-u,k):
                assert r not in P
                z[word({**P,r:1-k})]+=c*(1-2*k)
    return z

for R in (3,4,9,21):
    f=lambda r: 1 if r<=R else max(F(2*R-r,R),0)**3
    for g in (0,F(1,7),F(-3,8)):
        z=Counter()
        def add(c,terms):
            for key,val in terms.items(): z[key]+=val*c
        for r in range(1,2*R+1):
            for l,j in ((1,1),(2,g)):
                add(j*(f(r)+2*g*(r==1)),D(l,r))
                if f(r)!=f(r+1):
                    for off in (-r,r+1):
                        add(j*(f(r+1)-f(r)),flux(l,off))
        add(-2*g*g,D(2,1))
        assert all(v==0 for v in z.values())
        print('R',R,'g',g,'Pauli classes',len(z),'residual zero')
