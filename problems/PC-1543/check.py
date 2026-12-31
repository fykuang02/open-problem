from fractions import Fraction as Q
from itertools import product
from collections import Counter
z = Q(50,107)
u = z*z + z**3 + z**4
det = (1-z)*(1-u)-2*z*u
assert det < 0
print('det(I-M)',det)
# e=3, internal degree 2, Delta=5. Good colors 2,3. One edge among outside neighbors.
lists = [[s for s in range(64) if s.bit_count() >= m] for m in (3,3,2)]
count = 0
worst = Q(3)
for l1,l2,l3 in product(*lists):
    hist = Counter()
    for x in range(6):
        if not (l1 >> x)&1:
            continue
        for y in range(6):
            if x==y or not (l2 >> y)&1:
                continue
            for w in range(6):
                if (l3 >> w)&1:
                    hist[len({2,3}-{x,y,w})] += 1
    assert hist[0] <= 3*hist[1]
    mean = Q(hist[1]+2*hist[2],sum(hist.values()))
    assert mean >= Q(1,4)
    worst = min(worst,mean)
    count += 1
print('local list instances',count,'minimum expected missing count',worst)
