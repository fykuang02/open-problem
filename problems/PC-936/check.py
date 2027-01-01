from fractions import Fraction as Q
from itertools import product

for d in range(3,101):
    a=min(Q(2*(d-2),d+6),Q(2*(d-2),3*d-4))
    assert d-2-Q(d+2,2)*a>=2*a
    assert (d-2)*(1-Q(3,2)*a)>=a and 3*a<2
    if d<=7: print("d, exponent:",d,a)
# Exhaust the integration-by-parts identity on ternary cycles.
for v in product((-1,0,1),repeat=7):
    g=[v[(i+1)%7]-v[i] for i in range(7)]
    energy=sum(t**4 for t in g)
    assert energy==sum(v[i]*(g[i-1]**3-g[i]**3) for i in range(7))
    assert energy<=9*sum((g[i]-g[i-1])**2 for i in range(7))
print("2187 periodic tests passed")
