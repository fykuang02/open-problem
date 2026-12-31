from itertools import product, permutations
from fractions import Fraction as Q
from math import exp
def path(t,s,u):
    return sum((1+t[0]*s*x)*(1+t[1]*x*y)*(1+t[2]*y*u)
               for x,y in product([-1,1],repeat=2))
checks=0
for a,b,c in permutations([Q(1,3),Q(2,5),Q(4,7),Q(3,4)],3):
    for s,u in product([-1,1],repeat=2):
        assert path((a,b,c),s,u)*path((c,a,-b),s,u)==16*(1-(a*b*c)**2)
        checks+=1
x=3*exp(-5)
assert 8*x**4*(4-3*x)/(1-x)**2<.25
print("exact route checks",checks)
print("contour sum below 1/4")
