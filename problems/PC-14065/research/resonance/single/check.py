"""Rational endpoint checks for the single-scale estimates."""
from fractions import Fraction as Q

v = Q(6575, 10000)
b = Q(3,4)
e = Q(1,100)
c = 5*v-3
l = 6-8*v
theta = Q(3,5)
upper = c/(1-v)
assert upper < Q(84,100)
assert c+(2*v-1)*upper < Q(553,1000)
defect = 2*c-2*(1-v)*b
assert defect == Q(6125,100000)
assert 2*defect < Q(13,100) < (1-e)*l-Q(553,1000)
assert Q(16,100)-defect > Q(9,100)
assert (2+theta)*(2*v-1)-2 < 0
gap = (2+theta)*(c+(2*v-1)*b)-2*b+2*c-theta*(1-e)*l
assert gap == -Q(281,100000)
print("rho - p bound", defect)
print("conditional test exponent gap", gap)

def cubic(v):
    return 10*v**3 - 29*v**2 + 33*v -12

lo,hi=Q(65711311177888,10**14),Q(65711311177890,10**14)
assert cubic(lo)<0<cubic(hi)
dhi=(6-9*lo)/(lo-Q(1,2))
dlo=(6-9*hi)/(hi-Q(1,2))
assert dhi < Q(548,1000)
assert (6-8*hi)*(1-e)-dhi > Q(188,1000)
assert 1-dlo/hi < Q(168,1000)
print("critical nearby-cell saving exceeds 0.188 in the time exponent")
assert 1-(6-8*hi)*(1-e)+dhi-dlo/hi < -Q(2,100)
print("critical dispersion mismatch t*kappa*r/h has power below -0.02")
