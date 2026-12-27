"""Rational checks of the endpoint algebra and moment factors in README.md."""
from fractions import Fraction as F

nu=F(2,3)
h=F(6,11)
mu=h/(2-h)
assert mu==F(3,8)
assert 2/h-1==F(8,3)
assert 1-h/2==F(8,11)
star=nu/(F(1,2)+mu)
assert star==F(16,21)
# At the limiting h, each cost comparison is piecewise affine in lambda.
# Check breakpoints, including both clipping conventions at 4/5.
for l in (F(8,11),star,F(4,5)):
    m=min(mu*l,nu-l/2)
    a=max(0,F(3,2)*l+2*m+mu*l-2)
    assert m+a==mu*l
    assert 2*(m+a)<l and 2*(m+a)+6*m<=3*l
    assert 0<2*(l+m+mu*l-1)<l
    assert m+nu-1<0
    print("small lambda",l,"m",m,"clip exponent",a)
for l in (F(4,5),F(1)):
    m=min(mu*l,nu-l/2)
    a=max(0,l+m-1)
    assert m+a==F(1,3)
    assert 2*(m+a)<min(l,3*l-6*m)
    print("large lambda",l,"m",m,"clip exponent",a)
moment=lambda p:2/((1+p)*(2+p))
assert moment(nu)==F(9,20)
assert moment(2*nu)==F(9,35)
assert moment(2*nu)/(3*moment(nu)**2)==F(80,189)
for r in range(1,100):
    cost=sum(F(j,2)*(1-F(j,r)) for j in range(1,r))
    assert cost==F(r*r-1,12)
assert nu**2*(1-nu)==F(4,27)
print("triangular constants, mass bound factor: OK")
