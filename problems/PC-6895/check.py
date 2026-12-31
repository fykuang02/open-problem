from fractions import Fraction as F
from itertools import product
from math import isqrt
scale=10**12
lo=hi=F(0)
for i,j,k in product(range(2),repeat=3):
    x,y,z=(0,1)[i],(2,4)[j],(5,12)[k]
    a=F(z-x,(y-x)*(z-y))
    w=isqrt(isqrt(a*scale**4//1))
    assert F(w,scale)**4<=a<F(w+1,scale)**4
    sign=(-1)**(i+j+k)
    lo+=F(sign*w-(sign<0),scale)
    hi+=F(sign*w+(sign>0),scale)
assert F(18,10000)<lo<=hi<F(19,10000)
print('alternating three-probe fusion in',lo,hi)
