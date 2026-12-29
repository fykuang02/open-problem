"""Rational certificate for the modulated ring. No floating arithmetic is needed."""
from fractions import Fraction as F

def atan(x):
    # Alternating series, through orders 19 and 21.
    s=sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(10))
    return s,s+x**21/21
a,A=atan(F(1,5)); u,U=atan(F(1,239))
lo=16*a-4*U
hi=16*A-4*u
assert F("3.14159265")<lo<hi<F("3.14159266")
L=100000
b=F(157079632731,10**16)
x,X=lo/L,hi/L
assert 0<x<X<F("0.000032")
# tan x >= x; tan X <= X/(1-X^2/2)
r,R=F("1.9999"),F("2.0001")
assert r<x/b<X/((1-X*X/2)*b)<R
assert 2*X**2<F("3e-9")
assert 1/((1-b*b)*(1-X*X))<1+F("2e-9")
assert 2*r*(2-F("3e-9"))>F("7.99")
assert 4*F("0.0001")+2*(R+1)*F("3e-9")<F(".0005")
assert R**2+1<F("2.24")**2 and 40>(6+F(".0006"))**2
z=F("2.24")
assert F(1,4)+z/12+z**2/144<1 and z**2/144<1
assert 3**2*(1+1/r**2)<F("3.5")**2
t,s=F("1e-3"),F("1e-12")
assert F("3.25")*F(1,4)<1 and F("3.25")*(t+F(1,8))<1
assert F("3.5")*(t+s)<F(".004")
e=(4*t)**4/(1-(4*t)**2)
f=8*s/(1-8*s)
assert e<F("2.57e-10") and f<F("9e-12")
assert (F(13,37)+F(".001"))*t**2+e+f<F(".36e-6")
assert (F(4,37)-F(".001"))*t**2-e-f>F(".10e-6")
assert 1+(F(4,37)+F(".001"))*t**2+e+f<r+(F(13,37)-F(".001"))*t**2-e-f
upper=(1+F("2e-9"))*(1+F(".36e-6")/r)/(1+F(".10e-6"))**2
assert upper<1-F("1.7e-8")
print("L =",L," b =",b," t =",t)
print("r enclosed by",r,R," with rational perturbation and remainder checks passed")
print("F < ",upper," < 1 - 17/10^9",sep="")
