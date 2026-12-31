"""Algebraic test on a Gaussian oscillator, not a bath simulation."""
from fractions import Fraction as F
from math import prod
nu=F(1,100000)
assert 3*nu*5<F(1,3) and nu*4>(3*nu*5)**2
# Monomials indexed by (x,p,v), F=x.
def add(q,p):
    r=dict(q)
    for a,c in p.items(): r[a]=r.get(a,0)+c
    return {a:c for a,c in r.items() if c}
def apply(p,A):
    r={}
    for m,c in p.items():
        for i,j,d in ([(2,0,1),(0,2,-1)] if A else [(0,1,1),(1,0,-1)]):
            if m[i]:
                u=list(m)
                u[i]-=1
                u[j]+=1
                r=add(r,{tuple(u):d*c*m[i]})
    return r
def L(p,n=1):
    for _ in range(n): p=apply(p,False)
    return p
def B(p):return apply(p,True)
def moment(i):return 0 if i%2 else prod(range(1,i,2))
def ip(p,q):
    return sum(c*d*prod(moment(i+j) for i,j in zip(u,v)) for u,c in p.items() for v,d in q.items())
def test(f,g):
    # Compare n! times Taylor coefficients of epsilon^4 t^n.
    poly=[f,{},{},{},{}]
    for n in range(1,13):
        poly=[add(L(q),B(poly[i-1]) if i else {}) for i,q in enumerate(poly)]
        if n<4:continue
        rhs=0
        for a in range(n-3):
            for b in range(n-3-a):
                c=n-4-a-b
                rhs+=(-1)**a*ip(B(L(B(g),a)),L(B(L(B(f),c)),b))
        assert ip(g,poly[4])==rhs
        assert ip(g,poly[3])==0
for i in range(1,5):
    test({(0,0,i):1},{(0,0,i):1})
print("four polynomial tests through degree 12 in time, odd cancellation and dilute inequalities passed")
