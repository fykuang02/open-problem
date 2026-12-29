"""Exact local color sums and coefficient cancellation, standard library."""
from fractions import Fraction as F
from itertools import product
from collections import Counter

def neigh(x):
    return {tuple(v+(step if j==i else 0) for j,v in enumerate(x))
            for i in range(len(x)) for step in (-1,1)}
def colors(D,S,central,t):
    # Sum every defect spin assignment. Given these colors the background
    # sites in the union of stars are mutually compatible, so sum locally.
    near={x:neigh(x) for x in D}
    B=(-1,1) if central else (1,2)
    A=(-2,2) if central else (-1,-2)
    z=F(0)
    for v in product(A,repeat=len(D)):
        if any(a*c < -1 and x in near[y] for x,a in zip(D,v) for y,c in zip(D,v)):
            continue
        w=t**sum(abs(a)==2 for a in v)
        for y in S-set(D):
            w*=sum(t**(abs(c)-1) for c in B if all(a*c>=-1 or y not in near[x] for x,a in zip(D,v)))
        z+=w
    return z/(sum(t**(abs(a)-1) for a in B)**len(S))
def test(d):
    x=(0,)*d
    S=neigh(x)|{x}
    near=set().union(*(neigh(y) for y in S))-{x}
    hist=Counter(len(S & (neigh(y)|{y})) for y in near)
    assert hist=={2:2*d*d,1:2*d}
    for t in [F(1),F(7,6)]:
        for central in [True,False]:
            one=colors([x],S,central,t)
            assert one==(t/4**d if central else (1+t)**(-2*d-1))
            for y in near:
                Q=neigh(y)|{y}
                m=len(S & Q)
                two=colors([x,y],S|Q,central,t)
                assert two/one**2==(2**(m-1) if central else (1+t)**m)
    K=F(d*d+d+4,2)
    # u=tau+K*tau^2. Extract [tau^2] of the P-C pressure.
    coeff=K/2-F(1,8)-F(2*d+1,4)-1
    for cen,single,sign in [(True,F(1),-1),(False,F(1,2),1)]:
        a=-F(1,2)
        for m,count in hist.items():
            a+=F(count,2)*(2**(m-int(cen))-1)
        coeff+=sign*a*single**2
    assert coeff==0
    print('d',d,'axial',hist[1],'two shared',hist[2],'second coefficient',K)
for d in range(2,10):
    test(d)
