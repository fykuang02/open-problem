"""Finite-support variational certificates for the zero-frequency atom.
Each monomial is a sorted tuple of flattened indices 3*site + spin component.
Polynomials are densities of translation sums, so shifting a term is free.
"""
from fractions import Fraction as F
from functools import lru_cache
from collections import defaultdict, Counter
from itertools import combinations_with_replacement
from math import prod

def move(m,k):return tuple(x+3*k for x in m)
def center(m):return move(sorted(m),-(min(m)//3))
def deriv(p):
    out=defaultdict(int)
    for m,c in p.items():
        for n,v in enumerate(m):
            site,a=divmod(v,3)
            for step in (-1,1):
                for sign in (-1,1):
                    b=(a+sign)%3
                    d=(a-sign)%3
                    new=m[:n]+m[n+1:]+(3*site+b,3*(site+step)+d)
                    out[center(new)]+=sign*c
    return {k:v for k,v in out.items() if v}

@lru_cache(None)
def sphere(powers):
    if any(i%2 for i in powers):return F(0)
    return F(prod(prod(range(1,i,2)) for i in powers),prod(range(1,sum(powers)+2,2)))

@lru_cache(None)
def moment(m):
    counts=Counter(m)
    return prod(sphere(tuple(counts[3*j+i] for i in range(3)))
                for j in set(x//3 for x in m))

def group(p):
    out=defaultdict(list)
    for m,c in p.items():
        odd=tuple(sorted(x for x,w in Counter(m).items() if w%2))
        assert odd
        k=-(min(odd)//3)
        out[move(odd,k)].append((move(m,k),c))
    return out

def inner(p,q):
    s=F(0)
    for key in p.keys()&q.keys():
        for m,c in p[key]:
            for n,b in q[key]:
                s+=b*c*moment(tuple(sorted(m+n)))
    return s

j={(1,3):1,(0,4):-1}
def solve(terms,display=False):
    # Fractional elimination of Gram rows. Keep a certificate in the input basis.
    h=group(j)
    v=[group(deriv({m:1})) for m in terms]
    G=[[inner(p,q) for q in v]+[inner(p,h)] for p in v]
    piv=[]
    for k in range(len(v)):
        ix=next((i for i in range(len(piv),len(v)) if G[i][k]),None)
        if ix is None: continue
        t=len(piv)
        G[ix],G[t]=G[t],G[ix]
        row=G[t]=[a/G[t][k] for a in G[t]]
        for i in range(len(v)):
            if i!=t and G[i][k]:
                G[i]=[x-G[i][k]*y for x,y in zip(G[i],row)]
        piv.append(k)
    q={terms[k]:G[i][-1] for i,k in enumerate(piv) if G[i][-1]}
    r=defaultdict(F,j)
    for m,a in deriv(q).items():r[m]-=a
    b=group(r)
    assert all(inner(p,b)==0 for p in v)
    err=3*inner(b,b)
    print("inputs",len(v),"rank",len(piv),"bound",err,"rounded",round(float(err),9))
    if display:print("coefficients",[(m,str(a)) for m,a in q.items()])
    return err

def words(R,D):
    return [m for n in range(1,D+1,2)
            for m in combinations_with_replacement(range(3*R),n)
            if m[0]<3 and all(sum(x%3==a for x in m)%2==(a==2) for a in range(3))]
assert 3*inner(group(j),group(j))==F(2,3)
best=F(2,3)
for R in range(2,8):
    print("range",R,flush=True)
    a=solve(words(R,3),display=(R==2))
    assert 0<a<best
    best=a
print("All residuals orthogonal to the corresponding images.")

# Contraction of two normalized cross products, with a factor of two cleared.
def eps(i,j,k):
    return ((j-i)*(k-i)*(k-j))//2
for p in range(3):
    for z in range(3):
        for a in range(3):
            for d in range(3):
                val=sum(eps(a,b,p)*eps(b,z,d) for b in range(3))
                assert val==(p==z)*(a==d)-(p==d)*(a==z)
print("All 81 entries of the doubled recoupling matrix verified.")
