from fractions import Fraction as F
from math import sqrt, sin, pi

assert (F(33,100)/F(27,100))**2 < F(3,2)
assert (33*(1+F(27,100)*F(71,100)))**2 < 33**2*F(3,2)
assert F(22,1000)**2+33*F(22,1000)<F(73,100)
assert 2*F(22,1000)**2==F(968,10**6)
for N in range(8,41):
    for j in range(1,N):
        for u in (0.001,0.1,0.5,pi/2):
            assert 2*abs(sin((j-N/2)*u)) <= (N-2)*u+1e-14
for B in (.51,1,12.5):
    for r in (1.,33.,35200.):
        for s in (0.,.27,.49,.99):
            d = r*(1+s/sqrt(2))/sqrt(1+B)
            y = 2*(1-s)/(sqrt(d*d+4*(1-s))+d)
            assert abs(y*y+d*y-(1-s)) < 1e-12
print('Phase bound and scalar tests passed. Example floor = 0.000968 meV.')
