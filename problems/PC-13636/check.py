"""Exact density obstruction and small independent combinatorial tests."""
from fractions import Fraction as Q
from math import isqrt
from collections import Counter

m=34
eps=Q(3289,10**7)
p=Q(1,4)-eps/2
def roof(v):
    z=10**10
    return Q(isqrt((v*z*z).numerator//(v*z*z).denominator)+1,z)
S=sum((4*(m-j)-1)*j*eps*(1+2*j*eps) for j in range(1,m))
v=(p/m-p*p/(2*m*m),p/(4*m),2*S/(m*m))
upper=list(map(roof,v))
assert all(u*u>=x for u,x in zip(upper,v)) and sum(upper)<p
assert upper==[Q("0.0855634683"),Q("0.0428605425"),Q("0.1214080267")]
assert p-sum(upper)==Q(281,80000000)
print("density",2*p,"per half-cell",p)
print("rational ceilings",upper)
print("strict margin",p-sum(upper))

# Enumerate microscopic half-cell words with no adjacent ones.
def words(n):
    if n==0:yield ()
    else:
        for x in words(n-1):
            yield x+(0,)
            if not x or not x[-1]:yield x+(1,)
for m in [2,4]:
    tested=0
    for x in words(4*m):
        h=[0]
        for b in x:h.append(h[-1]+4*b-1)
        groups=[h[j::4] for j in range(4)]
        k=[min(len(g)//2,len(g)-max(Counter(g).values())) for g in groups]
        bad=sum(abs(h[i]-h[j])>2 for i in range(4*m+1) for j in range(i+2,4*m+1,4))
        assert k[0]*k[2]+k[1]*k[3]<=bad
        assert min(sum(x[i::4]) for i in range(4))**2<=2*bad
        tested+=1
    print("words checked",4*m,tested)
