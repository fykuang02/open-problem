"""PC-9122 checks of the finite vector decoupling inequality and grid sums."""
from fractions import Fraction as F
from itertools import product
from math import prod
from collections import defaultdict

alpha = F(35,24)
assert 2-alpha == F(13,24)
assert (2-alpha)/2 == F(13,48)
assert alpha/2 == F(35,48)

# A dependent three-label distribution with rare active labels.
m = 5
states = list(product(range(3),repeat=m))
def weight(x):
    return (21**x.count(0) *
            (1+3*sum(a==b!=0 for a,b in zip(x,x[1:]))) *
            (1+int(x[0]!=0 and x[-1]==2)))
norm = sum(map(weight, states))
P = {x:F(weight(x),norm) for x in states}

def probability(pred):
    return sum(p for x,p in P.items() if pred(x))

def measure(indices):
    result = defaultdict(F)
    for x,p in P.items():
        result[tuple(x[i] for i in indices)] += p
    return result

p = [measure([i]) for i in range(m)]
tv = sum(abs(P[x]-prod(p[i][(h,)] for i,h in enumerate(x))) for x in states)/2

def telescoping(near_radius):
    total = F(0)
    for i in range(m):
        far = list(range(max(0,i-near_radius)))
        near = list(range(len(far),i))
        yi = 1-p[i][(0,)]
        # Exact additive error for the far events, replacing the mixing input.
        joint = measure(far+[i])
        far_law = measure(far)
        error = sum(abs(joint[key+(h,)]-p[i][(h,)]*r)
                    for h in (1,2) for key,r in far_law.items())/2
        cost = 2*error
        for j in near:
            cost += 2*(probability(lambda x: x[i]!=0 and x[j]!=0) +
                       yi*(1-p[j][(0,)]))
        prev = measure(list(range(i)))
        full = measure(list(range(i+1)))
        actual = sum(abs(z-p[i][(key[-1],)]*prev[key[:-1]])
                     for key,z in full.items())/2
        assert actual <= cost
        total += cost
    assert tv <= total
    return total

print("Synthetic joint TV to product: %.8f" % float(tv))
for r in range(m):
    print("Near radius", r, " TV upper bound %.8f" % float(telescoping(r)))

n = 0
for R in (8,31,100,401):
    for r in (1,3,6):
        for s in (1,2,5,31,97,1031):
            for T in (1,3,11):
                v = (r/R)**float(alpha)
                omega = v*(R/s)**2
                raw = sum(8*k*(r/(k*s))**float(alpha) for k in range(1,R//s+1))
                inner = sum(8*k for k in range(1,(T*R)//s+1))*v
                assert raw <= (8/(2-float(alpha)))*omega*(1+1e-12)
                assert inner <= 8*T*T*omega*(1+1e-12)
                n += 1
print("Grid estimates checked:", n)
print("Finite checks only. No FK samples or tests of the assumed arm law.")
