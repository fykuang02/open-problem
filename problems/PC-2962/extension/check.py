"""Third coefficient from signed-axis orbit supports, using exact rationals."""
from itertools import product, combinations
from functools import lru_cache
from fractions import Fraction as F
from math import comb

@lru_cache(None)
def star(x):
    return frozenset([x]+[tuple(v + (s if i == j else 0) for i,v in enumerate(x))
                          for j in range(len(x)) for s in (-1,1)])
def near(x):
    return set().union(*(star(y) for y in star(x)))-{x}
def coeff(d):
    origin=(0,)*d
    close=near(origin)
    assert len(close)==2*d*d+2*d
    # In ordered pairs (x,y), require 0-x and at least one edge incident
    # to y. Double when 0-y absent to include the reverse order.
    rows=[0,0]
    for x in close:
        for y in (close|near(x))-{x, origin}:
            if any(i==j==0 for i,j in zip(x,y)): continue
            m=1 if y in close else 2
            a,b,c=star(origin),star(x),star(y)
            pairs=(len(a&b),len(a&c),len(b&c))
            excess=sum(pairs)-len(a&b&c)
            assert excess==3*(2*d+1)-len(a|b|c)
            for i,central in enumerate((1,0)):
                A=sum((2**(k-central) if k else 1) for k in pairs)
                B=2**(excess-2*central)
                assert type(B) is int
                rows[i]+=m*(B-A+2)
    return rows

rows=[coeff(k) for k in range(1,5)]
print('Ordered connected triple cumulants using all given axes')
for k,(c,p) in enumerate(rows,1):
    print('axes',k,'C',c,'P',p)

def constants(d):
    D=2*d+1
    c2=d*d-F(1,2)
    p2=3*d*d+d-F(1,2)
    dp2=4*d*d+d
    c3,p3=[F(1,3)-2*(a+F(1,2))
           +sum(F(comb(d,k)*rows[k-1][i],6) for k in range(1,5))
           for i,a in enumerate((c2,p2))]
    # Coefficient matching for u = lambda - 1 = tau + K tau^2 + J tau^3
    K=F(d*d+d+4,2)
    assert K/2-F(1,8)-F(D,4)-1+p2/4-c2==0
    J=-2*(-K/4+F(1,24)-(F(D,4)+1)*K+F(D*(D+1),16)
          +(dp2-D*p2)/4-2*c2+p3/8-c3)
    return c3,p3,K,J

def difference(v):
    while v:
        yield v[0]
        v=[b-a for a,b in zip(v,v[1:])]
for label,v in zip(('c3','p3','K','J'),zip(*(constants(d) for d in range(5)))):
    print(label,'in binomial basis',*(str(x) for x in difference(v)))
for d in (3,4,7,19):
    print('dimension',d,'K,J',*(str(x) for x in constants(d)[2:]))

for d in range(5):
    a,b,c,e=[comb(d,i) for i in range(1,5)]
    assert constants(d)==(F(1,3)-a+26*b+80*c+48*e,
                          F(1,3)+7*a+250*b+680*c+432*e,
                          2+a+b,4+8*a+F(45,2)*b+11*c-12*e)

def torus():
    # A separate test without support classes. On the 7^3 torus enumerate
    # ALL pairs and triples through 0, including disconnected tuples.
    d=3
    pts=list(product(range(7),repeat=d))
    N=len(pts)
    stars={x:frozenset(tuple(j%7 for j in y) for y in star(x)) for x in pts}
    @lru_cache(None)
    def sign_choices(adj):
        # Explicit sign sum over occupied stars constrained by incidences.
        k=2 if len(adj)==1 else 3
        pairs=list(combinations(range(k),2))
        return sum(all(bits[i]==bits[j] for (i,j),shared in zip(pairs,adj) if shared)
                   for bits in product((0,1),repeat=k))
    coeffs=[]
    for k in (2,3):
        c=p=0
        for other in combinations(pts[1:],k-1):
            S=[stars[x] for x in (pts[0],)+other]
            u=len(set.union(set(),*S))
            edges=tuple(not a.isdisjoint(b) for a,b in combinations(S,2))
            c+=sign_choices(edges)<<(7*k-u)
            p+=1<<(7*k-u)
        coeffs.append([F(c*N,k*2**k),F(p*N,k)])
    for i,(pair,triple) in enumerate(zip(*coeffs)):
        second=(pair-F(N*N,2))/N
        third=(triple-pair*N+F(N**3,3))/N
        assert second==(d**2-F(1,2),3*d**2+d-F(1,2))[i]
        assert third==constants(d)[i]
        print('7^3 torus',('C','P')[i],'log coefficients',second,third)
torus()
