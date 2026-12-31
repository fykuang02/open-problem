from itertools import product
from fractions import Fraction as F

for L in range(3,9):
    origin = (0,0,0)
    def neighbors(x):
        return {tuple((k + s*(j==i)) % L for j,k in enumerate(x))
                for i in range(3) for s in (-1,1)}
    A = neighbors(origin)
    delta, coeff = [], []
    for x in product(range(L), repeat=3):
        if x == origin:
            continue
        B = neighbors(x)
        delta.append(len((A^B)-{origin,x}))
        coeff.append(len(A&B)+(x in A))
    assert min(delta)>=8 and max(coeff)<=2
    print('period',L,'min commutator weight',min(delta),'max cross coefficient',max(coeff))
d = F(1,32)
assert 2*F(1,65)/(1-F(1,65))==d
assert 4*24*d*d < F(1,4)
assert d + 8*24*d*d < F(1,2)
print('upper edge-decision error at stated tolerance',d+8*24*d*d)
