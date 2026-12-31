from fractions import Fraction as Q
from math import factorial

def exp_lower(x, n):
    return sum(x**j/factorial(j) for j in range(n+1))

assert exp_lower(Q(451,80), 16) > Q(128*275,127)
assert exp_lower(Q(7,10),4) > 2
assert 7*Q(7,10)-Q(57,10)+Q(16,128)+Q(1,275) < 0
u = Q(33,95)
assert Q(31,12)*2*(u+u**3/3)>Q(93,50)
r = 274
e = (21*r+42*367-49*r-Q((14*r)**2,2187-r))/168
assert e == Q(2275,7652)
t = Q(31,2)
g = Q(11,400)
assert t-t*t/243 < Q(381,100)**2
upper = 8*(e+Q(381,100)*g+g*g/4)+(93-t)/275-Q(33,20)
assert upper < Q(93,50)
assert Q(28*243,1900000) < Q(3,50)**2
assert (1+3*Q(53,47))*Q(324,1900000)<g*g
assert g*g/1458>Q(1,2000000)
print('Entropy upper bound:', upper)
print('Mean leakage lower bound:',g*g/1458)
print('All scalar comparisons passed with rational arithmetic.')
