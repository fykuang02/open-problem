from fractions import Fraction as F
from math import factorial
# omega^2 = 36(1-gamma^2), gamma = 1-r^2/6+D*r^4/72
for D in [F(1),F(1,3),F(3,5)]:
    quadratic=36*2*F(1,6)
    quartic=-36*(F(1,36)+2*D/72)
    assert quadratic==12 and quartic==-(1+D)
a=(1+F(3,5))/24
assert 5*a==F(1,3)
for j,k,z,goal in [(2,1,90,F(1,45)), (4,5*a,945,F(8,945))]:
    assert k*F(factorial(j),z)==goal
    assert k*F(factorial(j+1),z)==(j+1)*goal
    print('power',j,'free and energy coefficients without pi or v:',goal,(j+1)*goal)
