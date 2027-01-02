"""Triplet threshold, shear curvature and finite dilation tests."""
from math import isclose
from fractions import Fraction as Q

for a in range(1,23):
    for b in range(1,23):
        S=a+b
        A4=Q(1,a**4)+Q(1,b**4)
        A5=Q(1,a**5)+Q(1,b**5)
        for nu in [Q(1,3),Q(1),Q(3),Q(9)]:
            F=3*(nu*A4+Q(2,S**4))
            B=7*nu*(1+2/nu)**2*A5
            ratio=S*B/(F*(2+4/nu))
            sharp=Q(7,3)*(nu+2)/(nu+Q(1,16))
            assert ratio>=sharp and (ratio==sharp)==(a==b)
base=Q(112,17)
assert (Q(14,3)-Q(81,400))/(Q(81,25)-Q(7,3))==Q(5357,1088)
for e,trap in [(Q(1,6),Q(27,15)),(Q(1,20),Q(29,13))]:
    left=base*((1-e)/(1+e))**2
    assert left>trap**2
    print("common error, required ratio, trap ratio",e,left,float(trap**2))

def v(x,y):
    return (x*x-y*y)/(x*x+y*y)**2.5
for x in [.7,1.5,3.0]:
    h=x*1e-4
    assert isclose((v(x,h)+v(x,-h)-2*v(x,0))/h**2,-7/x**5,rel_tol=2e-7)
r=1.2
for p in [6,4.5]:
    w=[5*r**(-2*j)-8*r**(-3*j)+4*r**(-p*j) for j in range(4)]
    z=[w[j+2]-(r**-2+r**-3)*w[j+1]+r**-5*w[j] for j in (0,1)]
    assert isclose(z[1]/z[0],r**(-p),rel_tol=1e-12)
    print("dilation power, ratio",p,z[1]/z[0])
