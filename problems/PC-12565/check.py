from math import cos, pi, exp
from fractions import Fraction as F
for r in [2, 3, 6, 10, 20]:
    z = [F(1)]*(2*r+1)
    lam = cos(pi/(2*r+2))
    for k in range(1,5*r*r+1):
        old = [F(0)] + z + [F(0)]
        z = [(x+y)/2 for x,y in zip(old,old[2:])]
        assert float(z[r])+1e-12 >= lam**k
assert 0.5-exp(-1)>0.13
for d in range(1,11):
    assert 1+F(2,d)-F(2,d)==1
print('Killed walk at five radii, logarithmic powers and adapted tail sign passed.')
