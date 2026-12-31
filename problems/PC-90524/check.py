"""Exact consistency of block powers and elementary symbol estimates."""
from fractions import Fraction as F
from math import sqrt
t=-F(4,3)
assert 1+3*t/4==0
assert 2+t==1+t/4
assert 2*(1+t/4)-t==F(8,3)
for k in [8,16,32,64,128,256]:
    w=sqrt(4+k*k)
    assert k/w>0.9
    assert 3<4*(k/w)**3<=4
    assert k*(w-k)<=2.000001
print('block power',t,'continuous mean power',2*(1+t/4)-t)
print('high-band group velocity and symbol checks passed')
