from fractions import Fraction as F
from math import isqrt
def bracket(z):
 w=F(1,2)
 a=w+z
 d=a*a-4*w*(1-w)*z
 m=10**10
 k=isqrt(d.numerator*m*m//d.denominator)
 assert F(k,m)**2<=d<F(k+1,m)**2
 return (a+F(k,m))/2,(a+F(k+1,m))/2
a,b,c=[bracket(F(i,20)) for i in range(1,4)]
lower=a[0]*c[0]-b[1]**2
assert lower>F(4,10000)
print('positive midpoint product difference exceeds',F(4,10000))
print('rational lower bound',lower)
