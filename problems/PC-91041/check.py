"""Rational enclosures of the comparison constants and transformed integrals."""
from fractions import Fraction as F
from math import isqrt

b = F(61,200)
c = F(3,20)
g = 8*b*(F(3,2)-4*c*b+8*c*c*b*b)/(1-4*c*b)
assert g < 4
assert 8*b*b<1
print("negative-side threshold",g)
def u(v):
    return 2*v/(1+v*v)
def Q(x):
    return (x+c)/(1+2*(x+c)**2)
scale = 10**9
def up(x):
    return -((-x.numerator*scale)//x.denominator)
def down(x):
    return (x.numerator*scale)//x.denominator

n=512
N=D=0
for j in range(n):
    l,h=F(j,n),F(j+1,n)
    x,y=u(l),u(h)
    sq=1-4*b*b*(1+x*x)
    z=F(isqrt(down(scale*sq))+1,scale)
    assert (z-F(1,scale))**2 <= sq <= z**2
    N+=up(2*y**4*z/(1+l*l))
    D+=down(2*x*x*(1-y*y)*Q(b*x)/((1+h*h)*z))
upper=F(N,n*scale)
lower=F(D,n*scale)
print("numerator <=",upper)
print("denominator >=",lower)
print("ratio <=",upper/lower)
assert upper < F(332,1000)
assert lower > F(84,1000)
assert upper < 4*lower

# Intermediate activities. Constants and enclosures from Section 4.
h,p=F(6,25),F(14,25)
M,D=F(1361,10000),F(369,200)
b1=F(11,50)
Z=F(13,80)
A=F(41,25)+F(18,25)*Z
dp=1+2*c*c+A*Z-4*c*b1+(2-A)*b1*b1
assert 8*b1*dp < F(5,2)*(1-4*c*b1)
assert 1+2*c*c+A*Z-8*c*b1>0  # derivative of w times d_upper
assert M*M*54>1
assert F(3,40)*h < (F(1,8)-h*h)*(1-4*c*h)/D
t0=F(93,50)
halfpi=F(11,7)
assert (F(157,100)/t0)**2>1-6*b1*b1
assert t0+4*h>halfpi/p
u=F(31,20)
assert u*u>F(3,10)*(halfpi/p)**2
s=u
term=u
for i in range(1,6):
    term*=u*u/((2*i)*(2*i+1))
    s+=term
assert u*u/(12*13)<F(1,50)
assert s+term/49 < F(23,10)
assert (u*u/3+u**4/15)>F(1,5)*F(23,10)**2

def test(l,r,z,w,depth):
    global accepted,discarded,deep
    min2=min(l*l,r*r)
    max2=max(l*l,r*r)
    w=min(w,Z-min2)
    if z>w:
        discarded+=1
        return
    rmax=min(Z,max2+w)
    lo=1+2*c*c+4*c*l+2*min2+(F(41,25)+F(18,25)*(min2+z))*z
    hi=1+2*c*c+4*c*r+2*max2+(F(41,25)+F(18,25)*rmax)*w
    q=min2+(h+c)*l+h*c+(1-4*c*h)*z
    torque=h*(1-8*rmax)+(F(5,2)*q/hi if q>=0 else 4*q/lo)
    if l>=0:
        factor=1-p*p*2*max(0,b1-r)/(3*M)
        assert factor>0
        target=2*max(0,M-z/(2*D))*factor
    else:
        assert r<=0
        v=max(0,halfpi-p*(t0-4*r))
        assert v<1
        target=p*v/(2-v*v)
    if torque>p*p*(r+h)+target:
        accepted+=1
        deep=max(deep,depth)
        return
    assert depth<28
    if r-l>w-z:
        m=(l+r)/2
        test(l,m,z,w,depth+1)
        test(m,r,z,w,depth+1)
    else:
        m=(z+w)/2
        test(l,r,z,m,depth+1)
        test(l,r,m,w,depth+1)

accepted=discarded=deep=0
test(-h,F(0),F(0),Z,0)
test(F(0),F(177,500),F(0),Z,0)
print("shifted torque boxes accepted, discarded, max depth",accepted,discarded,deep)
