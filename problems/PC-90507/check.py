"""Rational enclosure of the marked path sums. Python 3, no libraries."""
from fractions import Fraction as F
from math import isqrt
p=F(13,50)
q=1-p
d=p+q*(2*p**3-p**6)
cap=2*(1-q**3)/(2-q**3)
unit=10**12
def down(x):return F(x*unit//1,unit)
def up(x):return -down(-x)
def sqrt_lo(x):return F(isqrt(x*unit**2//1),unit)
def sqrt_hi(x):return sqrt_lo(x)+F(1,unit)
def cos_bounds(j,n): # cos(2*pi*j/n), n a power of two
    j=min(j%n,(-j)%n)
    if j==0:return F(1),F(1)
    if 2*j==n:return F(-1),F(-1)
    if 4*j==n:return F(0),F(0)
    if 4*j>n:
        a,b=cos_bounds(n//2-j,n)
        return -b,-a
    a,b=cos_bounds(j,n//2)
    return sqrt_lo((1+a)/2),sqrt_hi((1+b)/2)
def params(c):
    a=1+3*p*p-2*p*c
    R=a*a-4*p*p
    l=down(2*p/(a+sqrt_hi(R)))
    u=up(2*p/(a+sqrt_lo(R)))
    def B(z):return (1-p*p)/(a-p*p-p*z)
    assert 0<l<=u and u*u<d and B(u)>0
    return l,u,down(B(l)),up(B(u))
def residual(j):
    a,b=cos_bounds(j,32)
    c,e=cos_bounds(2*j,32)
    l,_,bl,_=params(a)
    _,u,_,bu=params(b)
    def sub(x,y,z):return 1-p*p*(2*(1+p*p-2*p*x)+y+z*z/d)/(1-p*p)**2
    lo=sub(a,max((l-p)**2,(u-p)**2),1-p*l)
    hi=sub(b,max(l-p,p-u,0)**2,1-p*u)
    vals=[B*B*H/(1-x*x/d) for B,H,x in
          [(B,H,x) for B in (bl,bu) for H in (lo,hi) for x in (l,u)]]
    return max(abs(min(vals)-F(188,100)-F(284,100)*b-F(188,100)*e),
               abs(max(vals)-F(188,100)-F(284,100)*a-F(188,100)*c))
r=F(7,5)
assert p*(2+r)<1
_,u,_,B=params((r+1/r)/2)
assert B*B/(1-u*u/d)<31
folded=sum(up(residual(j))**2 for j in range(32))/32
tail=2*31/r**30
total=4*cap**2+folded+tail**2
print('folded residual <=',up(folded),'tail <=',up(tail),'sum <=',up(total))
assert total<F(7,2)
l,u,_,_=params(F(1))
G0=(1-p*l)**2/((1-p*p)*sqrt_lo((1+3*p*p-2*p)**2-4*p*p))
G1=u*G0
odd=p*G0*(1+p*F(7,2))
even=G1/(1-p*p*F(7,4))
assert max(odd,even)<F(99,100)
print('odd ratio <=',up(odd),'even ratio <=',up(even))
print('PASS')
