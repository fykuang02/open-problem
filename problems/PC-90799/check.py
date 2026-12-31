from fractions import Fraction as F
from math import isqrt
def atan(x,n):
    assert 0<x<1
    return sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(n))
lo=16*atan(F(1,5),16)-4*atan(F(1,239),9)
hi=16*atan(F(1,5),17)-4*atan(F(1,239),8)
a=F(779,879)
s=a*a/(1-a*a)*(1-1/(2*(1+a)))
m=10**16
l=F(isqrt(s*m*m//1),m)
r=l+F(1,m)
assert 1<l<r and l*l<=s<r*r
fmax=r-lo/2+atan(1/l,41)
fmin=l-hi/2+atan(1/r,40)
intercept=fmin-s*r/(2*(1+s))
cost=4*fmax/(lo*a*a)
assert intercept>0 and cost<F(99995,100000)
print('tangent intercept times 1e10, floor',int(intercept*10**10))
print('relative exchange loss times 1e10, ceiling',-((-cost*10**10)//1))
