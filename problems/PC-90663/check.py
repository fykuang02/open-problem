from fractions import Fraction as F
from math import factorial,cosh,sinh,exp
for k in range(2,26,2):
    assert F(k,2*2**k*factorial(k))==F(1,4*2**(k-1)*factorial(k-1))
print("spin series multiplicities checked through order 24")
# Constant density of states occupation check on the real line
def f(x):
    return 1/(1+exp(x))
for x in (-5,-.5,1,7):
    s=sum(f(i/100-x/2)-f(i/100) for i in range(-4000,4001))/100
    assert abs(s-x/2)<1e-11
    print("x",x,"integral",round(s,10))
# First positive zero of the *truncated law* on the imaginary axis
from math import pi,sin,cos
for u in (0,.3,.6):
    j=1e-6
    z=pi*(1+j/(2*(1-u)))
    r=cos(z/2)+j*z*sin(z/2)/(4*(1-u))
    assert abs(r)<10*j*j
    print("u",u,"residual / j^2",round(r/(j*j),5))
