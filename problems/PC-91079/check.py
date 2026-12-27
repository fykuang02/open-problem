import sympy as s
F,G,P,U=s.symbols('F G P U',positive=True)
B=(1-F)**2*G/(1-G)
p=s.Rational(1,4)
P=p*B/(1+p*B)
assert s.factor(P/(1-P)/p-B)==0
assert s.factor((1-F+U)*(1-F)*G/(1-G)-B-U*B/(1-F))==0
print("empty renewal series and delayed-exit decomposition OK")
alpha=s.Rational(1,3)
r,eps,a=s.symbols('r eps a',positive=True)
val=s.integrate(eps**2*r*s.exp(-a*r/eps**alpha),(r,0,s.oo))
assert s.simplify(val-eps**s.Rational(8,3)/a**2)==0
print("integrated upper envelope",val)
# Exhaust all renewal compositions for a two-point lattice block control.
from itertools import product
from fractions import Fraction as Q
for m in range(1,8):
    for cap in (1,3):
        z=Q(2,3)
        got=sum((z**sum(x)*Q(1,2)**m for x in product((1,3),repeat=m) if max(x)<=cap),Q())
        assert got==((z+(z**3 if cap==3 else 0))/2)**m
print("14 capped sum-maximum identities OK")
