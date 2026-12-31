from fractions import Fraction as F
from itertools import product
Z=F(91,25)
c=F(10001,10000)
theta=F(9999,10000)
assert c*theta<1 and Z/theta==F(36400,9999)
n=0
for a,b,d,e in product((F(0),F(1,3),F(1),Z), repeat=4):
    s,t=a+b,d+e
    y=Z/(1+c*s)/(1+c*t)
    eff=Z*(1+s)*(1+t)/(1+c*s)/(1+c*t)
    assert y==eff/(1+s)/(1+t) and eff<=Z
    assert c*y/(1+c*s)<=c*y/(1+s)
    n+=1
for power in range(1,11):
    x,m=F(1,5),F(1,25)
    assert x**power-(x-m)**power <= power*m*x**(power-1)
print(n,'clique tests and 10 marking tests passed')
print('critical lower bound',Z/theta)
