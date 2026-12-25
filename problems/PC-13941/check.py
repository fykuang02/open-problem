"""Rational margins for the site/bond comparison, plus a small exact coloring check."""
from fractions import Fraction as F
from math import factorial
import itertools

def exp_lower(n):
    return sum(F(n**k,factorial(k)) for k in range(301))

q = 2**200
# e < 11/4 from the first four terms and a geometric majorant on n>=4.
assert F(8,3)+F(1,24)*F(5,4) < F(11,4)
vacancy = F(11,4)**60/(2*q)
badbond = 2/exp_lower(48)
assert 2*vacancy+badbond < F(1,500)**7
print("vacancy+bond failure below 500^-7")
# Sum all lengths >=4. The polynomial prefactor below includes both types of loops.
x = F(3,500)
a = lambda n: 4*(2*(2*n+3)**2+n**2)*x**n
assert a(5)/a(4)<F(1,50)
assert a(4)*F(50,49)<F(1,100)
print("dual circuit union below %.10f" % (a(4)*F(50,49)))
# Edge expansion at exp(2 beta J)=7 on a cycle, including vacancies.
# Multiply both partition sums by exp(beta J) per active edge, keeping
# unnormalized equal-spin weights 7, opposite-spin weights 1.
for occupied in itertools.product((0,1),repeat=5):
    V = [j for j in range(5) if occupied[j]]
    edges = [(i,(i+1)%5) for i in V if occupied[(i+1)%5]]
    joint = [0,0]
    percolation = [0,0]
    for signs in itertools.product((-1,1),repeat=len(V)):
        s = dict(zip(V,signs))
        weight = 7**sum(s[i]==s[j] for i,j in edges)
        joint[0] += weight
        joint[1] += weight*s.get(0,0)*s.get(2,0)
    for bits in itertools.product((0,1),repeat=len(edges)):
        c = {v:v for v in V}
        for (i,j),on in zip(edges,bits):
            if on:
                c = {r:(c[i] if v==c[j] else v) for r,v in c.items()}
        weight = 6**sum(bits)*2**len(set(c.values()))
        percolation[0] += weight
        if 0 in V and 2 in V and c[0]==c[2]:
            percolation[1] += weight
    assert joint==percolation
print("all 32 occupancy patterns passed the exact sign-connectivity check")
