from fractions import Fraction as F
from math import comb
def tri(i,j):
    # x^i y^j on 0<x,y<1, x+y>=1
    return (F(1,i+1) - sum(F((-1)**k*comb(j+1,k),i+k+1) for k in range(j+2)))/(j+1)

def far(i,j):
    return F(9,4)*(tri(i+3,j+1)+tri(i+1,j+3)+2*tri(i+2,j+2)-tri(i+1,j+1))

def moments(v):
    m=sum(F(3,3+2*i)*x for i,x in enumerate(v))
    b=sum(F(3,3+2*i+2*j)*x*y for i,x in enumerate(v) for j,y in enumerate(v))
    c=sum(far(2*i,2*j)*x*y for i,x in enumerate(v) for j,y in enumerate(v))
    return m,b,c

for v, expected in [
    ([1,F(-3,5)], (F(16,25),F(76,175),F(107069,560000))),
    ([1,F(-3,2),F(9,16)], (F(191,560),F(16777,98560),F(8651801,220774400)))
]:
    m,b,c = moments(v)
    assert (m,b,c) == expected
    threshold = b/(6*(m*m-c))
    limit = (m*m-b/3)/c
    if len(v)==2:
        assert threshold == F(121600,366921)
    else:
        assert limit == F(39467392,25955403) > F(152,100)
    print("m b C", m,b,c,"threshold",threshold,"limit",limit)
