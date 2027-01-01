"""Rational bounds for the two-branch quadratic constant."""
from fractions import Fraction as F

D=10**8
p=[F(x,D) for x in [12314968,43179116,28667003,15838913]]
assert sum(p)==1
a,b,c,d=[1/x for x in p]
aa=a+4*b+c
bb=2*a+2*b
cc=4*a+b+d
det=aa*cc-bb*bb
assert det>0
lower=min(4*(cc-2*bb*g+aa*g*g)/det for g in [0,2])
X=[]
for u,h,g in [(-2438437,67269948,0),(158055444,21496038,2)]:
    u,h=F(u,D),F(h,D)
    X.append((u,h,2-u-2*h,2*g-2*u-h))
t=F(84436999,D)
upper=max(t*x*x+(1-t)*y*y for x,y in zip(*X))
print("lower rational",lower)
print("upper rational",upper)
assert F(3892894,10**7)<lower<=upper<F(3892897,10**7)
print("constant interval displayed approximately",float(lower),float(upper))
print("single conjugate pair lower constant",F(4,9))

# Boundary witnesses in (6). The weighted cost excludes the zero-weight index.
for omit,(u,h,c,d),g in [(0,(2,0,0,0),2),(1,(-F(1,3),1,F(1,3),-F(1,3)),0),(2,(0,0,2,0),0),(3,(F(1,2),F(1,2),F(1,2),-F(3,2)),0)]:
    assert u+2*h+c==2 and 2*u+h+d==2*g
    assert max(v*v for i,v in enumerate((u,h,c,d)) if i!=omit)<=F(1,4)
print("all four zero-weight witnesses checked")
