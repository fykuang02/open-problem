"""Finite partition diagnostics. No simulated KAM eigenstates."""
from fractions import Fraction as F
from math import exp
from itertools import product

# Conditional on a random mask, a normalized Gaussian field has variance
# equal to its mass. Compare the exact product with direct enumeration.
weights = [F(1,10),F(2,10),F(3,10),F(4,10)]
a = [F(1,2),F(1,3),F(1,4),F(1,5)]
b = [F(1,3),F(1,3),F(1,2),F(1,2)]
direct = 0.
for choices in product(range(3), repeat=4):
    p = F(1)
    mass = F(0)
    for i,t in enumerate(choices):
        p *= (1-a[i]-b[i],a[i],b[i])[t]
        if t:
            mass += weights[i]
    direct += float(p)*exp(-float(mass)/2)
errors = []
for refinement in (1,4,16,64,256):
    prod = 1.
    qvar = F(0)
    mixed = F(0)
    M = F(0)
    target = F(0)
    for m,x,y in zip(weights,a,b):
        r = float(x+y)
        prod *= (1-r+r*exp(-float(m)/(2*refinement)))**refinement
        # Gaussian fine cells of mass m/refinement have E[X^2 Y^2]=(m/refinement)^2.
        qvar += 2*m*m/refinement
        mixed += m*m/refinement
        M += (x+y)*m
        target += (x*x+y*y)*m
    if refinement == 1:
        assert abs(prod-direct)<1e-13
    recovered = prod*exp(float(M-target)/2)
    err = abs(recovered-exp(-float(target)/2))
    errors.append(err)
    print('refinement',refinement,'quadratic variance',qvar,'cross variance',mixed,
          'CF error',format(err,'.7f'))
assert all(y<x for x,y in zip(errors,errors[1:]))
p = F(3,10)
print('one-direction masked fourth moment',3*p,'Gaussian',3*p*p)
assert 3*p > 3*p*p
