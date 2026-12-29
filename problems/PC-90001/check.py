from fractions import Fraction
from itertools import product
from collections import Counter
from math import ceil

# Check all ordered-event paths, including ties, and the conditioning bound.
for r in (1, 2, 4, 8):
    hist = Counter()
    for a in product(range(r, 2*r+1), repeat=4):
        steps = sorted((Fraction(j, v), i) for i, v in enumerate(a)
                       for j in range(1, v+1))
        x = [0]*4
        for t, (s, i) in enumerate(steps, 1):
            x[i] += 1
            assert all(abs(x[j]*s.denominator-s.numerator*a[j]) <= s.denominator
                       for j in range(4))
            assert sum(x) == t
            if t >= 16:
                assert 16*x[3] >= t
                assert all(t*abs(a[j]*x[3]-a[3]*x[j]) <= 64*r*x[3]
                           for j in range(3))
            hist[a[3], tuple(x)] += 1
        assert tuple(x) == a
    assert all(n <= (1 + 128*r//sum(x))**3 for (_,x), n in hist.items())
    print("radius", r, "paths", (r+1)**4, "conditioned positions", len(hist))
