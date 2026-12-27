"""Exact tests for averaged pair loss and dyadic weights."""
from fractions import Fraction as F
from itertools import product


def cap(x, r):
    return min(x, r)


def pair(E, width, r):
    # Uniform post-collision energy on [(E-width)/2,(E+width)/2].
    lo, hi = (E-width)/2, (E+width)/2
    if lo == hi:
        return 2*cap(lo, r)
    # Antiderivative of the capped energy.
    def primitive(x):
        return (x*x-max(x-r, 0)**2)/2
    return 2*(primitive(hi)-primitive(lo))/(hi-lo)


count, peak = 0, F(0)
for b, r in product(range(1, 21), range(1, 41)):
    E, b, r = F(40), F(b), F(r)
    before = cap(E-b, r)+cap(b, r)
    for width in range(40-2*int(b), 41):
        after = pair(E, F(width), r)
        loss = max(before-after, 0)
        assert after >= 2*r-r*r/E
        ratio = E*loss/min(b, r)**2
        assert ratio <= 1
        peak = max(peak, ratio)
        count += 1
print('exact angular tests:', count, 'largest normalized loss:', peak)

tested = 0
for n in range(2, 65):
    for j in range(n-1, 84):
        for k in range(j+1):
            left = 8*min(k, n)-5*j-3*k
            right = -3*abs(j-n)-3*abs(k-n)
            assert left <= right+8
            tested += 1
print('dyadic exponent checks:', tested)
