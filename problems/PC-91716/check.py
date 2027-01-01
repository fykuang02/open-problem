"""Constants and local flow algebra for PC-91716, using standard Python."""
from fractions import Fraction as F
from itertools import product
from math import gamma, prod

def moment(j):
    m=gamma((4*j+2)/3)/(prod(range(1,2*j,2))*gamma(2/3))
    ratio=2**(-j)*gamma(1+(4*j+2)/3)*gamma(1.5)/(gamma(1.5+j)*gamma(1+2/3))
    assert abs(m-ratio)<1e-12
    return m

m1,m2,m3=map(moment,range(1,4))
v=m2-m1*m1
gain=v**2/(m3-m1*m2+2*m1*v)
assert 0<gain<m1
print(f'mean {m1:.12f}, gain {gain:.12f}, C* {m1-gain:.12f}')
for j in [(1,-1,2,-2),(3,1,0,-4),(4,1,-3,-2)]:
    assert sum(j)==0
    taken=predicted=0
    for r in product([1,2,5],repeat=4):
        t=sum(a*b for a,b in zip(r,j))
        a=F(-t,sum(r))
        new=sum(b*(x+a)**2 for b,x in zip(r,j))
        old=sum(b*x*x for b,x in zip(r,j))
        assert old-new==F(t*t,sum(r))
        taken+=old-new
        predicted+=F((r[0]-r[1])**2,2*sum(r))*sum(x*x for x in j)
    assert taken==predicted
print('3 flows x 81 resistance samples: exact optimization and exchangeability passed')
for N in range(2,43):
    interior=set(product(range(1,N),repeat=2))
    bonds={frozenset(((i,j),(i+a,j+b))) for i,j in interior for a,b in [(1,0),(0,1),(-1,0),(0,-1)]}
    used=set()
    for i,j in product(range(1,N-1),repeat=2):
        if (i+j)%2:continue
        q=[(i,j),(i+1,j),(i+1,j+1),(i,j+1),(i,j)]
        faces={frozenset(x)for x in zip(q,q[1:])}
        assert faces<=bonds and not used.intersection(faces)
        used.update(faces)
    assert len(bonds-used)<=8*N
print('checkerboard block disjointness and boundary count passed for N=2..42')
