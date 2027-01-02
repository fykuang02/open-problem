"""Checks for the predicted hit distribution and the Palm normalization."""
from fractions import Fraction as F
from math import sin, cos, cosh, tan, exp, log, sqrt, pi
for j in range(1,100):
    th = pi*j/100
    x = -2*log(tan(th/2))
    assert abs(cosh(x/2)*sin(th)-1)<2e-14
    assert abs(cosh(x/2)**(-2/3)*2/sin(th)-2*sin(th)**(-1/3))<1e-12
n = 20000
du = 60/n
weights=[(i+.5)*du for i in range(n)]
assert abs(sum(exp(-u) for u in weights)*du-1)<1e-6
# Sample derivative radius squared by integrating with the exp(-u) density.
assert abs(sum(u*exp(-u) for u in weights)*du-1)<1e-6
xs = [du*(i+.5)-30 for i in range(n)]
z = sum(cosh(x/2)**(-2/3) for x in xs)
from math import tanh
exact = F(1)
for j in range(1,6):
    exact *= F(6*j-3,6*j-1)
    vals = sum(tanh(x/2)**(2*j)*cosh(x/2)**(-2/3) for x in xs)/z
    assert abs(vals-float(exact))<.0001
    print("moment",2*j,"target",exact,"strip [-30,30]",round(vals,7))
print("Rice factor per unit length", 1/(pi*sqrt(2)))
