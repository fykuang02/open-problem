"""Exact inequalities for the triangular-orbit criterion. Standard library only."""
from fractions import Fraction as F
from math import factorial
from collections import Counter

A=F(181,50)
H=F(17,10)
U=F(601,100)
def exp_low(x,n=22):
    assert x>=0
    term=F(1)
    s=term
    for k in range(1,n+1):
        term=term*x/k
        s+=term
    return s
def exp_high(x,n=22):
    assert 0<=x<n+2
    return exp_low(x,n)+x**(n+1)/factorial(n+1)/(1-x/(n+2))

assert 4*F(314,100)**2>3*A*A
mult=Counter(m*m+m*n+n*n for m in range(-3,4) for n in range(-3,4))
assert [mult[k] for k in range(1,5)]==[6,0,6,6]
w=1/exp_low(A)
assert 6+6*w*w+6*w**3+16*w**4*(5-4*w)/(1-w)**2 < U
assert exp_low(H+3/U**2+4/U**3)>U
assert 1-H/A>F(1,2)
assert 4/(F(314,100)*F(27,10)*A) < 1-F(68,100)
print("scaled triangular mass < 6.01 and energy + A < 1.70")

for cap,end in [(F(1,2),610),(F(1,8),680)]:
    margin=F(100)
    for k in range(500,end):
        l,r=F(k,1000),F(k+1,1000)
        delta=F(3,4)/l+(cap**2-1)*l
        rho=1/exp_high(A*delta/2)
        assert 0<rho<1
        lb=A*(1-r)+F(14,11)*(rho-rho**3/9)
        margin=min(margin,lb-H)
    assert margin>0
    print("shear cap",cap,"exclusion margin in thousandths >=",margin*1000//1)
for cap,smin in [(F(1,2),F(68,100)),(F(3,8),F(61,100))]:
    for s in [smin,F(1)]:
        C=(s+1/s)/2+F(2,3)*s*cap**2
        assert (C-1)/(C+1)<F(294,1000)**2

def z(r):
    return 2*A*r/(1-r*r)
assert 2*A>3*(2+z(F(1,20))**2)
margin=F(100)
for i in range(100,588):
    l,r=F(i,2000),F(i+1,2000)
    x=z(l)
    C=sum((F(3,2)*x)**(2*j)/factorial(2*j) for j in range(10))
    d=(5+4*C)/9-exp_high(3*r*x)
    assert d>0
    margin=min(margin,d)
print("orbit inequality, 488 cells, exponential margin in millionths >=",margin*10**6//1)
