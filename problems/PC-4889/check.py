"""Symbolic signs, line integral, constants and numerical independent quadrature."""
from fractions import Fraction as F
from math import pi
from scipy.integrate import quad
import sympy as s

x,y,z=s.symbols("x y z", real=True)
r2=x*x+y*y+z*z
u=(x*x+3*y*y)/(2*r2)
assert s.simplify(3*z*z/r2-1+s.Rational(3,2)*(x*x-y*y)/r2-(2-3*u))==0
assert s.simplify(1-((z*z+(x*x-y*y)/2)/r2)**2-u*(2-u))==0
U=1/s.sqrt(r2)
assert s.simplify(-s.diff(U,x,2)/2-3*s.diff(U,y,2)/2-(2-3*u)*U**3)==0
line=s.factor((4*(x*x/2+2*z*z)-5*(x*x+z*z))/3/(x*x+z*z)**2)
assert s.simplify(line-(z*z-x*x)/(x*x+z*z)**2)==0
print("dipolar line integral",line)
sign=F(12**2-4**2,(20**2+4**2)**2)
assert sign==F(1,1352)
print("uniform negative coefficient at least",sign)
for a,b in [(1,0),(2,1),(12,4),(20,4)]:
    f=lambda t: (a*a/2+2*b*b-2.5*t*t)/(a*a+b*b+t*t)**2.5
    value=quad(f,-float("inf"),float("inf"),epsabs=1.e-13)[0]
    exact=float(line.subs({x:a,z:b}))
    assert abs(value-exact)<1.e-11
    print("x,z",a,b,"quadrature %.10f" % value)
# Check the cross weight and the bounded leading constants in the proof.
p,q=s.symbols("p q")
assert s.expand(p*(1-q)+q*(1-p)-(p-q)**2-p*(1-p)-q*(1-q))==0
assert 3*pi/8/12**5 < 1/2704
print("cross weight identity and tail sign check passed")
