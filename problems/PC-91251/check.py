"""Finite checks of the symmetric block identities. Python 3 standard library."""
from math import comb, cosh, exp, log, pi, sqrt
from fractions import Fraction as Q
from itertools import combinations, product

for n in range(3,11):
    for k in range(2,n):
        gamma=Q(k*k,2*k-1)
        assert Q(k,2)<gamma<Q(n,2)
        B=comb(n-1,k-1)
        assert Q(comb(n,k),B)==Q(n,k)
        for r in range(1,k):
            t=Q(k,k+r)
            assert -2*k*t+(k+r)*t*t<=-gamma
            for m in range(0,2*k+1):
                # exponent at t is minimized there when r=k-1
                t2=Q(m,k)
                if r==k-1: assert -2*k*t2+(k+r)*t2*t2>=-gamma
print("36 (N,k) combinatorial and conditional Gaussian rates passed")

for n,k in [(3,2),(4,3),(5,3),(6,2)]:
    blocks=list(combinations(range(n),k))
    b=comb(n-1,k-1)
    best=0
    for signs in product((-1,1),repeat=len(blocks)):
        d=[sum(e for e,S in zip(signs,blocks) if i in S) for i in range(n)]
        norm=sum(t*t for t in d)
        assert (norm==n*b*b)==(len(set(signs))==1)
        if len(set(signs))>1:best=max(best,norm)
    print("N k",n,k,"largest mixed norm squared",Q(best,b*b),"strictly below",n)

# Test block positivity under an exchangeable product law, without joint Gaussian tails.
for n,k in [(4,2),(5,3),(6,4)]:
    blocks=[S for S in combinations(range(n),k) if 0 in S]
    lhs=rhs=0
    for x in product((-1,1),repeat=n):
        f=[x[0]+sum(x[j] for j in S)**2-2*k for S in blocks]
        lhs+=sum(f)**2
        rhs+=sum(z*z for z in f)
    assert lhs>=rhs
print("three product-law positivity tests passed")

# Ratio of the exact one-block MSE to its leading asymptotic.
p=.2
for k in [2,3,5]:
    ratios=[]
    for a in [2,4,8,16,32]:
        dx=.01
        v=sum(exp(-(j*dx)**2/(2*k*a*a))/cosh(j*dx+log(p/(1-p))/2)
              for j in range(-4000,4001))*dx/pi
        ratios.append(round(v,6))
    assert sorted(ratios)==ratios and .998<ratios[-1]<1
    print("k",k,"ratios",ratios)
