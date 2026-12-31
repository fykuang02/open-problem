from itertools import product
from math import prod, cos, pi
for L in range(6,44,2):
    for twist in [0,1]:
        z={}
        for j,k in product(range(L), repeat=2):
            x=(j-k)%L
            y=(j+k+twist)%L
            z[x,y]=z.get((x,y),0)+1
            d=abs(cos(pi*(2*j+twist)/L)-cos(pi*(2*k+twist)/L))
            assert d+1e-12>=8*min(x,L-x)*min(y,L-y)/L**2
        assert max(z.values())==2
print("Both parity grids passed for 19 sizes")
from fractions import Fraction as F
for v in product([F(i,4) for i in range(5)],repeat=4):
    p=[prod(x if y else 1-x for x,y in zip(v,b)) for b in product(range(2),repeat=4)]
    D=sum((x-F(1,2))**2 for x in v)
    assert 16*sum(i*i for i in p)==prod(1+4*(x-F(1,2))**2 for x in v)
    assert sum(abs(i-F(1,16)) for i in p)**2<=16*D
print("625 four-mode laws passed")
