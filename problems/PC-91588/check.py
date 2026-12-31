"""Exhaustive small-scale check of both shell budgets and mass transport."""
from fractions import Fraction as F
from itertools import combinations

for R in range(1,4097):
    shells=[2**i for i in range(R.bit_length())]
    assert sum(R*s for s in shells)<=2*R*R
    for S in shells:
        assert 3*sum(s*s for s in shells if s<=S)<=4*S*S
        assert sum(s>S for s in shells)==(R//S).bit_length()-1
print("dyadic budget checks passed for 4096 radii")
# Arbitrary subsets in a 1D radius-R cell partition, one component.
for R in range(1,7):
    sites=list(range(-R,R+1))
    for n in range(1,len(sites)+1):
        for active in combinations(sites,n):
            if 0 not in active:
                continue
            cost=sum(F(1,sum(abs(x-y)<=R for y in active)) for x in active)
            assert cost<=2
print("incoming reciprocal-volume bound passed for radii 1 to 6")
