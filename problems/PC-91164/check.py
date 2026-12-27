"""Exact checks of the disjoint-piece estimate and the two force examples."""
from itertools import product, combinations
from fractions import Fraction as F
from collections import Counter
from math import comb


def norm2(c):
    return sum(x*x for x in c.values())


def test(word):
    qmax = 0
    h = [0]*4
    for i, j in combinations(range(len(word)+1), 2):
        block = word[i:j]
        weights = Counter()
        for k in range(i, j):
            weights[word[k]] += k+1
        allpairs = set(block)
        m = len(allpairs)
        h[m] = max(h[m],len(block))
        seen = Counter()
        sums = q = 0
        last = i
        for k in range(i,j):
            seen[word[k]] += k+1
            if len(seen) == m:
                assert len(set(word[last:k])) < m
                sums += norm2(seen)
                q += 1
                last = k+1
                seen.clear()
        assert len(seen)<m and sums <= norm2(weights)
        qmax = max(qmax,q)
    for m in range(1,4):
        h[m] = max(h[m],h[m-1])
        assert h[m]+1 <= (1+qmax)*(h[m-1]+1)


for w in product(range(3), repeat=7):
    test(w)
print(f"Words={3**7} contiguous sublists={3**7*comb(8,2)} all passed")

for k in [4,8,16,64]:
    f = [0]*k
    for i in range(k-1):
        f[i] -= 1
        f[i+1] += 1
    ratio2 = F(sum(x*x for x in f), k-1)
    assert ratio2 == F(2,k-1)
    print(f"Straight unit chain k={k} squared test value={ratio2}")
# A central particle and two neighbors with acute angle, cosine 1/3.
# Their chord has squared length 4/3. Off-diagonal dot product is positive.
for a,b in product(range(11),repeat=2):
    assert 2*a*a+2*b*b+F(2*a*b,3) >= 2*(a*a+b*b)
print("Acute three-particle contact test passed for 121 nonnegative weight pairs.")
