"""Rational verification of numerical inequalities in SATURATION.md."""
from fractions import Fraction as F
from math import factorial

def require(c):
    if not c:
        raise ArithmeticError("Saturation estimate failed")

def exp_upper(t):
    # Positive series terms with a geometric tail starting at index n.
    n=128
    require(0<=t<n)
    return sum(t**k/factorial(k) for k in range(n)) + t**n/factorial(n)/(1-t/(n+1))

T=F(49,200)
C=F(1001,1000)
# cosh(1/32) <= 1/(1-1/(2*32**2)).
require(1/(1-F(1,2*32**2))<=C)
u=[1,2,3,3,3,2,1]
norm=sum(x*x for x in u)
c=F(sum(x*y for x,y in zip(u,u[1:])),norm)
R=37
require(norm==37 and c==F(34,37) and F(sum(u)**4,norm**2)<R)
for d,g,rho in [(F(2,9),F(11,2),F(1,10**14)),(F(1),F(8),F(1,10**18))]:
    s=R*rho/d
    require(0<s<1)
    gamma=(4*(C-c)+g+8*s)/(1-s)
    require(gamma >= 4*C)
    p=s/(1-s)*exp_upper(gamma/T)
    exponent=F(1,2)-F(22,7)*C*p/(4*T)
    require(exponent > (F(385339,10**6) if d<1 else F(431170,10**6)) > F(3,8))
    print("density <=",rho,"rate <", (gamma*1000000//1+1),"/10^6, occupation <", (p*1000000//1+1),"/10^6, decay exponent >",exponent*1000000//1,"/10^6")
print("Both decay bounds exceed 3/8.")
