from fractions import Fraction as F
from math import factorial as fac
def exp_upper(x):
    assert 0<=x<1
    return 1/(1-x)
b=F(1,200)
u=F(63,100)
k=2*exp_upper(b)-1
r=k*exp_upper(b*u*k**4/4)
c=u*(1+r+r*r)/F(196,100)
old=sum(F((-1)**j*2**(2*j+1),fac(j)*fac(j+1)*(2*j+1)) for j in range(4))
assert old>F(1073,1000) and 3*u*old/2>1 and c<1
print('old test lower bound',3*u*old/2)
print('new test upper bound in thousandths',1+c*1000//1)
