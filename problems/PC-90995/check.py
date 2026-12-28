"""Rational certificate for the bandwidth theorem. Only the standard library."""
from fractions import Fraction as F
from math import factorial

def exp_bounds(x,n=16):
    s=sum(x**j/factorial(j) for j in range(n+1))
    assert 0<x<n+2
    return s,s+x**(n+1)/factorial(n+1)/(1-x/(n+2))

b=F(5,4)
delta=b-1
e=delta**2/(8*b+delta**2)
d=delta*e
B=2*delta**2*e
B1=5*delta**3/4
B2=9*delta**4/4
h=F(4,25)
outer=h*h-d*d-B-d*((b+h)**2+b*b/4)/h
assert outer>F(1,600)
print("outer margin",outer,float(outer))

z=F(23,50)
c=F(5,8)
lo=exp_bounds(1/z)[0]
assert lo*(1/z-1)>5
assert z+1/(1+lo/5)<1-h
pmin=1/(1+exp_bounds(b/z)[1]/5)
pmax=1/(1+exp_bounds(1/c)[0]/5)
assert pmin>F(6,25) and pmax<F(51,100)
Q=delta**2/4
J=F(3,8)
assert z*z+F(6,25)*F(19,25)-Q>J
assert c*c-Q==J
print("reciprocal wait cutoff",z,"positive mass bounds",float(pmin),float(pmax))

# A1 and A2 bound |J'|/J, |J''|/J at the worst normalized endpoint.
assert (J+Q)==c*c
A1=max(2*c,b)*(1+Q/J)+delta*Q/J
A2=max(6*c*c,b*b)*(1+Q/J)+delta**2*Q/J
print("A1 A2",A1,A2)
R=B+h*h+h*d
assert R<J and delta**2<J
cost=(6*J*B+B2+(2*h+d)*J*A1+(3*h+d)*B1
      +2*(B1+(3*h+d)*B)*A1+R*A2+2*(B+d*d/4)*A1**2)
margin=2*J**2-cost+(J-delta**2)*(J-R)
assert margin>F(9,100)
print("curvature margin",margin,float(margin))
print("all rational inequalities passed")
