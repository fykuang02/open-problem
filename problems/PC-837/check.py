from itertools import product
from fractions import Fraction as F
def bonds(l,r):
    return [frozenset(((i,j),((i+dx)%l,(j+dy)%l))) for i,j in product(range(l),repeat=2) for dx,dy in [(r,0),(0,r)]]
for l in [6,8,10,12]:
    a,b=bonds(l,1),bonds(l,2)
    assert len(set(a))==len(set(b))==2*l*l
    for edge in a[:2]:
        touching=[e for e in b if e&edge]
        assert len(touching)==8
        assert all(sum(bool((e|edge)&y) for y in b)==11 for e in touching)
    print(l,'8 inner and 11 outer incidences per translated bond')
# test a jump-only tent for two crossing affine branches
for z in [F(i,20) for i in range(12,21)]:
    x=F(4,5)
    h=F(1,12)
    e=lambda y:min(2*y,3*z-y)
    assert (2*e(x)-e(x-h)-e(x+h))/h==3*max(0,1-abs(x-z)/h)
assert F(2*8*11,4)==44
print('weighted switch and prefactor passed')
