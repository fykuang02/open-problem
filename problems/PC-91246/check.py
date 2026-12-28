"""Algebra checks for the weak-barrier theorem. Standard library only."""
from fractions import Fraction as F
from math import sinh,cosh
from math import comb

def check(d):
    a=(1-d)/2
    b=(1+d)/2
    k=1-d*d
    def coeff(m):
        return (k*(m+1)*(d+(b**m-a**m)/2)
                +(1+7*d)*b**(m+1)+(7*d-1)*a**(m+1)-d**(m+1)-7*d)
    def moment(m):
        # Integrate each linear and quadratic spline separately.
        terms=[(F(1), k*d,-7*d),(b,k/2,1+7*d),(a,-k/2,7*d-1),(d,0,F(-1))]
        return sum(sum((c*comb(p,j)*(-1)**j*r**(p+m-1)/(j+m-1))
                       for p,c in [(1,l),(2,q/2)] for j in range(p+1))
                   for r,l,q in terms)
    assert coeff(2)==coeff(4)==0 and coeff(6)==7*d*k**3/8
    for m in range(2,39,2):
        assert coeff(m)==moment(m)*(m-1)*m*(m+1)
    def spline(t):
        u,v,w=max(F(0),b-t),max(F(0),a-t),max(F(0),d-t)
        return (k*(d*(1-t)+(u-v)/2)+
                ((1+7*d)*u**2+(7*d-1)*v**2-w**2-7*d*(1-t)**2)/2)
    for j in range(51):
        t=F(j,50)
        p0=(4*d**3*t+d**3-2*d*d+14*d*t*t-4*d*t+d-2*t*t)/4
        if t<=min(a,d):
            val=p0
        elif t<=a:
            val=p0+(d-t)**2/2
        elif t<=d:
            val=(1-d)**3*(3-8*t)/8
        elif t<=b:
            val=(k*(d*(1-t)+(b-t)/2)+((1+7*d)*(b-t)**2-7*d*(1-t)**2)/2)
        else:
            val=d*(1-t)*(k-7*(1-t)/2)
        assert spline(t)==val,(t,d,spline(t),val)
    assert spline(b)==d*(1-d)**2*(4*d-3)/8

def compare(a,x):
    b=1-a
    d=b-a
    u,v=a*x,b*x
    R=sinh(u)*sinh(v)/(2*a*b*x*sinh(x))
    def F1(t):return cosh(t)/(t*sinh(t))-1/t**2
    def F2(t):return (cosh(t)/(t*sinh(t))-1/sinh(t)**2)/2
    J=(R*(F1(u)-F1(v))+R**2*(F2(u)-F2(v)))/8
    N=((1-d*d)*x*(2*d*sinh(x)**2+sinh(x)*sinh(d*x))
       +(cosh(x)-cosh(d*x))*(sinh(d*x)-7*d*sinh(x)))
    J2=N/(64*a*a*b*b*(1-d*d)*x**3*sinh(x)**2)
    assert abs(J-J2)<8e-12
    # Direct branch integration of h*(T h)^2/2.
    def diff(t):
        return ((t/2+R*sinh(u*t)/sinh(u))**2-
                (t/2+R*sinh(v*t)/sinh(v))**2)/8
    n=2048
    num=sum(diff(j/n)*(1 if j in (0,n) else 4 if j%2 else 2)
            for j in range(n+1))/(3*n)
    assert abs(J-num)<2e-11
    return J

for j in range(1,40):check(F(j,40))
print("39 rational shapes, 19 moments and 51 spline values per shape: passed")
for a in [.03,.17,.25,.4,.49]:
    print(a,[round(compare(a,x),9) for x in [.5,2,5,10,30]])
