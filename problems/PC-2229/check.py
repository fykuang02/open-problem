"""Finite shell counts and continuum-profile checks, only standard Python."""
from itertools import product
from math import pi, cos, sin, exp
beta, J = 1.0, 2.0
omega = 4*beta*J

def vectors(energies):
    for occ in product((-1, 0, 1), repeat=len(energies)):
        yield sum(e*x for e, x in zip(energies, occ)), 2**occ.count(0)

for L in (10, 14, 18):
    es = [2*J*abs(cos(2*pi*j/L)) for j in range(L//2)]
    E = sum(e*(exp(-beta*e)-exp(beta*e))/(2+exp(beta*e)+exp(-beta*e)) for e in es)
    lower = E-L**0.6
    Z = sum(m for s, m in vectors(es) if lower <= s <= E)
    assert Z > 0
    errors = []
    for k, e in enumerate(es):
        data = list(vectors(es[:k]+es[k+1:]))
        R = sum(m for s, m in data if lower+e <= s <= E-e)
        both = sum(m for s, m in data if lower <= s-e <= E and lower <= s+e <= E)
        assert both == R and 2*R <= Z
        errors.append(abs(R/Z-1/(1+exp(beta*e))**2))
    print("L", L, "shell count", Z, "max finite edge discrepancy", format(max(errors), ".6f"))
c = 0.65
a = c/8
assert 1/(1+exp(0.5))**2 > 1/8 and 4*a <= 1
for u in (0, .25, .5, 1, 2, 4):
    target = 1/(1+u*u)
    y = target*(1+exp(-omega)*(u*sin(omega*u)-cos(omega*u)))/(1-exp(-omega))
    z = sin(c*u)/(c*u) if u else 1
    assert abs(y-target) <= 2*exp(-omega)
    assert abs(z-1) <= (c*u)**2/6+1e-14
    print("u", u, "truncated", format(y, ".8f"), "slow", format(z, ".8f"))
