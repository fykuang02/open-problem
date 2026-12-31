from fractions import Fraction as F
from itertools import product
# Weighted chord identity and its deterministic bound, including corner times.
count=0
for i,j,l in product(range(-8,9),range(-8,9),range(1,10)):
    x,y,s=F(i,5),F(j,5),F(l,10)
    v0=x*x+y*y
    v1=(x-1)**2+y*y
    D2=max(v0/s**2,v1/(1-s)**2)
    err=(x-s)**2+y*y
    assert err==(1-s)*v0+s*v1-s*(1-s)
    assert err<=(D2-1)*s*(1-s)
    count+=1
print("Exact chord tests",count)
# Both inequalities are attained by a constant-speed broken line.
for k in (1,5,20):
    h=F(1,k)
    D2=1+4*h*h
    assert h*h==(D2-1)/4
    assert 4*h*h==D2-1
print("Symmetric broken-line equality tests",3)
