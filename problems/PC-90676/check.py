"""Check the angular average integral and mass interpolation in exact arithmetic."""
from fractions import Fraction as F
from math import comb, factorial

def moment(a,b):
    # Integrate r^a s^b exp(-2r-2s) over r>=s, using t=r-s.
    return sum(F(comb(a,j)*factorial(a-j+b)*factorial(j),
                 4**(a-j+b+1)*2**(j+1)) for j in range(a+1))

distance = 32*(moment(3,2)+moment(1,4)/3)
assert distance == F(35,16)
assert 1/distance > F(3,8)
print("Hydrogen product mean distance",distance)
a,b = F(5,16),F(999,2000)
for j in range(1,200):
    t=F(j,200)
    reciprocal=(1-t)/a+t/b
    z=(1-t)/a/reciprocal
    cost=a*z*z/(1-t)+b*(1-z)**2/t
    assert cost==1/reciprocal
    assert cost<=(1-t)*a+t*b
    if j==100:
        print("Equal-mass one-minority bound",cost)
        assert cost<F(385,1000)
bulk=2*F(1841,4000)*F(13,12)
assert bulk==F(23933,24000)<1
assert 2*F(1841,4000)*F(12,11)>1
physical=F(247,500)*F(183615,183715)
assert physical<F(49374,100000)
print("13-particle bulk fraction",bulk)
print("Conditional physical all-count coefficient",physical)
