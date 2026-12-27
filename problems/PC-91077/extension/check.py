"""Exact small-size checks for PC-91077. Python 3, standard library."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import permutations
from math import prod


def alternants(n):
    powers = range(n)
    perms = [(p, (-1)**sum(a > b for i, a in enumerate(p) for b in p[i+1:]))
             for p in permutations(powers)]
    for k in powers:
        f = defaultdict(int)
        for p, sig in perms:
            for q, tau in perms:
                f[tuple(a + b + n*(a == k) for a, b in zip(p, q))] += sig*tau
        yield {key: val for key, val in f.items() if val}


def elementary(xs):
    poly = [1]
    for x in xs:
        poly = [a+x*b for a,b in zip(poly+[0],[0]+poly)]
    return poly


for n in range(2,6):
    fs = list(alternants(n))
    x = list(range(1,n))
    e = elementary(x)
    ei = elementary([Q(1,y) for y in x])
    P = [(-1)**i*a for i,a in enumerate(e)] + [0]*(4*n)
    W = [sum(P[i]*P[d-i] for i in range(d+1)) for d in range(4*n)]
    h = [1]
    for d in range(1,n+1):
        h.append(-sum(P[i]*h[d-i] for i in range(1,d+1)))
    fac = (-1)**(n+1)*prod(x)*prod((a-b)**2 for a in x for b in x if a>b)
    for k, f in enumerate(fs):
        coeff = defaultdict(int)
        for a, z in f.items():
            assert sum(a)==n*n and sum(i>=2*n for i in a)<=1
            coeff[a[0]] += z*prod(y**m for y,m in zip(x,a[1:]))
        for p in range(3*n):
            r = p-(2*n-1)
            if r >= 0:
                U = (-1)**k*ei[k]*P[k-r] if r<=k else 0
            else:
                U = (-1)**k*ei[k]*sum(W[i-r]*h[k-i] for i in range(k+1))
                U -= W[-r-1]*sum((-1)**i*ei[i]*h[i+1] for i in range(k))
            assert fac*U == coeff[p], (n,k,p,fac*U,coeff[p])
        for g in fs:
            fold = defaultdict(int)
            for a, z in g.items():
                fold[tuple(i%(2*n) for i in a)] += z
            left = sum(z*fold.get(tuple((2*n-2-i)%(2*n) for i in a),0)
                       for a,z in f.items())
            right = n*sum(z*g.get((4*n-2-a[0],)+tuple(2*n-2-i for i in a[1:]),0)
                          for a,z in f.items())
            assert left == right, (n,k,left,right)
    print(f"N={n}: all {n*3*n} coefficient tests, {n*n} twisted pairings passed")


def diagrams(s,cap):
    if s==0:
        yield ()
    for k in range(min(s,cap),0,-1):
        for rest in diagrams(s-k,k):
            yield (k,)+rest


def ratio(n,lam):
    return prod(1+Q(1,2*n+j-2*i) for i,k in enumerate(lam,1)
                for j in range(1,k+1))


for n in (32,64):
    count=0
    for s in range(13):
        col=ratio(n,(1,)*s)
        for lam in diagrams(s,s):
            for i in range(s+1):
                j=s-i
                if len(lam)>=max(i,j):
                    assert abs(ratio(n,lam)-col) <= Q(10*i*j,n*n)
                    count+=1
    print(f"N={n}: {count} long-column comparisons passed through degree 12")
