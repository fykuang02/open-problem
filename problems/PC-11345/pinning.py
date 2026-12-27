"""Sensitivity of the LE extrapolation, using Jiang et al. Fig. S7(a-c)."""
from fractions import Fraction as F
lo,mid,hi = [[F(v,10000) for v in pair] for pair in ((213,144),(215,149),(217,154))]
for W,m,M in zip((6,9),mid,lo):
    print("width",W,"representative response floor",float(3*m*m/W),"lower reading",float(3*M*M/W))
b=3*mid[1]-2*mid[0]
a=6*mid[0]+9*b
f=lambda x: a*x-54*b*x*x
assert [f(F(1,w)) for w in (6,9)]==mid
print("intercept",float(b),"window",float(3*lo[1]-2*hi[0]),float(3*hi[1]-2*lo[0]))
print("minimum curvature",float(108*b))
print("width 12",float((3*mid[1]-mid[0])/2),float(f(F(1,12))))
