from itertools import combinations_with_replacement
# Enumerate repeated levels. Count in half-unit bands, h is linear
# in its open transition region for this combinatorial support check.
from fractions import Fraction as Q
total = 0
for x in combinations_with_replacement(range(-2,3), 5):
    for b in (Q(j,4) for j in range(-13,14)):
        if not any(abs(v-b)<1 for v in x):
            continue
        u=sum(min(1,max(0,(1+b-v)/2)) for v in x)
        for k in range(6):
            if abs(u-k)<1:
                assert any(abs(x[j]-b)<=1 for j in (k-1,k) if 0<=j<len(x))
                total+=1
print('Endpoint support checks, including ties:',total)
