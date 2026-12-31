from fractions import Fraction as F
from itertools import product
# Tail estimates for a test majorant a_j = 2^(-distance to nearest cut).
for n in (4, 10, 40, 100):
    for r in range(6):
        ds = [min(abs(j),abs(j-n)) for j in range(-100,n+101)]
        assert sum(F(1,2**d) for d in ds if d>r) <= 4*F(1,2**r)
# Commuting union bound on arbitrary positive diagonal joint weights.
w = {x:1+sum(i*b for i,b in enumerate(x))**2 for x in product((0,1), repeat=8)}
assert sum(v for x,v in w.items() if any(x)) <= sum(v*sum(x) for x,v in w.items())
print('Cut counting and correlated union-bound checks passed.')
