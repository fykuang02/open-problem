"""Exact clock and limiting-equation tests. Python standard library."""
from collections import defaultdict
from itertools import product
from math import lcm, exp, log
from fractions import Fraction as F

# Clock combinatorics hold for any nondecreasing positive weights.
# Use w(j)=j with scaled integer reciprocals to exercise every possible path.
n = 11
scale = lcm(*range(1, n+3))
W = [0, 0]
for i in range(1, n+2):
    W.append(W[-1]+scale//i)
cases = 0
for steps in product((-1, 1), repeat=n):
    local = defaultdict(lambda: 1)
    clock = defaultdict(int)
    local[0] += 1
    x = 0
    for step in steps:
        y = x+step
        clock[x,y] += scale//local[y]
        local[y] += 1
        x = y
    def err(i):
        return abs(clock[i,i-1]-clock[i,i+1])
    def w(i):
        return W[local[i]]
    for x in range(-n-1, n+2):
        assert w(x) == clock[x-1,x]+clock[x+1,x]+(x==0)*scale
        # Both of the lower-bound comparisons in Section 2.
        assert w(x-2)+w(x+2)+err(x-1)+err(x+1)+scale >= w(x)
        assert w(x-1)+w(x+2)+err(x+1)+scale >= w(x)
        # Signed clock comparison (5), retaining the initial visit.
        lhs = w(x+2)-w(x)-clock[x+3,x+2]+clock[x-1,x]
        correction = ((x+2==0)-(x==0))*scale
        assert abs(lhs-correction) == err(x+1)
        cases += 1
print("Clock comparisons at path-centre pairs:", cases)

# Visit rates of a limiting five-site profile, in rational arithmetic.
count = 0
for left, middle_l, middle_r, right in product(range(1, 6), repeat=4):
    c, d = right, left
    m = middle_l+middle_r
    a, b = right+middle_r, left+middle_l
    mp = F(m*(a+b), 2*(m*(a+b)+a*c+b*d))
    ap = mp * F(a*(m+c), m*(a+b))
    bp = mp * F(b*(m+d), m*(a+b))
    cp, dp = ap * F(c,m+c), bp * F(d,m+d)
    assert ap+bp == mp+cp+dp == F(1,2)
    assert (cp/c+dp/d)*m == mp
    assert (ap/a-bp/b)*m*(a+b) == mp*(c-d)
    count += 1
print("Rational limiting profiles:", count)

for margin in (0.01, 0.05, 0.1):
    b, kappa = margin/4, 1-margin/4
    assert exp(-b)*log(2*kappa) > log(2)-margin
    assert exp(-b)*log(3) > log(2)
print("Full and partial doubling margins: OK")
