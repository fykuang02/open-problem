"""Finite algebra checks for PC-12912. Standard library, no random inputs."""
from fractions import Fraction as F
from itertools import combinations, product
from math import exp, pi, sqrt

def conv(t, u, v):
    # Independent formula integrating step functions over their common cuts.
    cuts = sorted(x for x in {F(0),t,*u,*(t-y for y in v)} if 0 <= x <= t)
    return sum((b-a)*sum(x <= (a+b)/2 for x in u)*sum(y <= t-(a+b)/2 for y in v)
               for a,b in zip(cuts,cuts[1:]))

def hazard(t, u, v, rates):
    return sum(r*max(0,t-x-y) for (x,y),r in zip(product(u,v),rates))

paths = [(F(0),F(1,3),F(1,3),F(7,3)), (F(0),F(2,7),F(5,2)), (F(0),F(4,3))]
n = 0
for u,v in combinations(paths,2):
    rates = [F(1,17+j) for j in range(len(u)*len(v))]
    for k in range(81):
        t,h = F(k,15),F(1,12)
        assert conv(t,u,v) == hazard(t,u,v,[F(1)]*len(rates))
        def H(t):
            return hazard(t,u,v,rates)
        right = sum(r for (x,y),r in zip(product(u,v),rates) if x+y <= t)
        assert (H(t)-H(t-h))/h <= right <= (H(t+h)-H(t))/h
        # Error bound for a convex hazard compared to exp(t).
        sec_error = max(abs(float(H(x))-exp(float(x))) for x in (t-h,t,t+h))
        assert abs(float(right)-exp(float(t))) <= (
            2*sec_error/float(h)+exp(float(t+h))*float(h)/2+1e-12)
        n += 1
print("Convolution, derivative and secant error checks:", n)
# Every assignment of two positive lengths on a triangle, k=3 environments.
n = 0
def distance(triple):
    x,y,z = triple
    return min(x,y+z)
for environments in product(list(product([1,4],repeat=3)), repeat=3):
    edge_min = [3*min(xs) for xs in zip(*environments)]
    assert distance(edge_min) <= 3*min(map(distance,environments))
    n += 1
print("Scaled edge-minimum metric inequalities:", n)
# Truncated Euler product coefficients for log Gamma(1+w) at 0.
N = 100000
var = sum(1/j**2 for j in range(1,N+1))
third = -2*sum(1/j**3 for j in range(1,N+1))
assert 0 < pi**2/6-var < 1.00001/N
assert abs(third/(var*sqrt(var))+1.1395471) < 2e-5
print("Euler product truncation at",N,"variance %.7f, skew %.7f" % (var, third/var**1.5))
print("Only finite checks. The volume, shape and bridge inputs are assumed.")
