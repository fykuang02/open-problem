"""Arithmetic of the scale transfer. Run using Python 3 with assertions enabled."""
from fractions import Fraction as F

def cubic(v):
    return 10*v**3-29*v**2+33*v-12

def powers(v):
    l=6-8*v
    c=5*v-3
    d=(l-v)/(v-F(1,2))
    lo=(d-c)/(2*v-1)
    hi=c/(1-v)
    g=(lo-c)/v
    return lo,hi,g,2-(hi+c)/g,(lo-c)/hi

left,right=F(6571,10000),F(6572,10000)
for _ in range(90):
    mid=(left+right)/2
    if cubic(mid)<0:
        left=mid
    else:
        right=mid
assert cubic(left)<0<cubic(right)
h=(left+right)/2
lo,hi,g,b,z=powers(h)
assert max(abs(lo-hi),abs(g-hi),abs(b-h),abs(z-h))<F(1,10**25)
print("critical width",f"{float(h):.14f}")
print("locked scales lambda,beta,gamma,rho:",
      *(f"{float(x):.10f}" for x in [6-8*h,hi,g,hi*h]))
print("width | all-time exponent | resolvent exponent | mass upper exponent")
for v in [h,F(6572,10000),F(6573,10000),F(6574,10000),F(6575,10000)]:
    lo,hi,g,b,z=powers(v)
    assert (6-8*v)*(1/(4*(2*v-1))+F(1,4))>F(74,100)>lo-(5*v-3)
    assert b>0 and g>F(7,10)
    print(*(f"{float(x):.12f}" for x in [v,b,z,2/z-1]))
v=F(6575,10000)
lo,hi,g,b,z=powers(v)
assert lo>F(75018,100000)
assert 5*v-3-(1-v)*lo-(1-lo)/8==-F(47,70560)
assert F(11,9)*F(6,11)==F(2,3)
assert 2+F(11,9)*(F(6,11)-2)==F(2,9)
print("two-input conditional test and pointwise exponents passed")
