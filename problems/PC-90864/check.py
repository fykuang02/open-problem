from fractions import Fraction as F
from math import sqrt, cos, pi
h = F(1,5)
assert h*(1-h*h)==F(192,1000)
s = 1-F(1,32)-F(45,1024)
k,U = F(76,100),F(9,2)
q = (4*k-F(384,1000)*(2-U/5))/(F(999,1000)*U)
margin = s*s*k*k-2*q*(1-k*k)
assert margin > F(2,1000)
print('upper comparison margin',margin)
k=F(14,100)
assert F(265,1000)**2 > k/2
bound = (F(57,8)*(1+F(265,1000)-2*k*k)+k/100)/(k*k)
assert bound<450
print('lower comparison denominator',bound)
for L in range(5,30):
    grid=[cos(2*pi*j/L) for j in range(L)]
    t=[(u+v)/2 for u in grid for v in grid]
    for i,m in enumerate((0,1/4,0,9/64),1):
        assert abs(sum(x**i for x in t)/L**2-m)<1e-12
    assert sum(sqrt(1-x) for x in t)/L**2>s
print('Momentum averages passed for 5 through 29.')
