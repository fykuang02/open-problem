"""Finite, exact checks for PC-91710."""
from fractions import Fraction as F
from math import factorial
from itertools import product

# Three independent odd vertices each with two possible marks or none.
prob = [(F(1, 3), F(1, 2)), (F(2, 5), F(1, 3)), (F(1, 2), F(1, 2))]
def law(row, independent):
    a, b = row
    ab = a*b if independent else F(0)
    return [(0,0,1-a-b+ab), (1,0,a-ab), (0,1,b-ab), (1,1,ab)]

def below(bounds, k):
    ans = F(0)
    for states in product(*(law(p, j<k) for j,p in enumerate(prob))):
        if all(sum(s[i] for s in states) <= bounds[i] for i in range(2)):
            ans += states[0][-1]*states[1][-1]*states[2][-1]
    return ans

for bounds in product(range(4), repeat=2):
    vals = [below(bounds, k) for k in range(4)]
    assert vals == sorted(vals)
print("all 16 count bounds passed")

# Taylor order 10 for exp(-x) bounds it above at x >= 0.
# qlo = 1 - T_10(u) <= 1-exp(-u). It is nonnegative on [0,1.048]
# by grouping the pairs (u-u**2/2), (u**3/6-u**4/24), ...
# (1+q)exp(-q) is decreasing for q >= 0.
def mul(a,b):
    out = [F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[i+j] += x*y
    return out

qlo=[F(0)]+[F((-1)**(j+1),factorial(j)) for j in range(1,11)]
ub=[F(0)]*101
power=[F(1)]
for j in range(11):
    for i,x in enumerate(power):
        ub[i]+=x*F((-1)**j,factorial(j))
    power=mul(power,qlo)
poly=mul([F(1)]+qlo[1:],ub)
c=F(1048,1000)
h=sum(2*v*c**(i+2)/(i+2) for i,v in enumerate(poly))
assert h<1
print("H_3(1.048) rational upper bound rounded up in millionths:", -((-h*10**6)//1))
