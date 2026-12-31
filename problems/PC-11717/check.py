from fractions import Fraction as Q
from math import factorial

a = Q(24048,10000)
assert (12+a)**2 <= Q(3,2)*12**2
assert Q(9,8)**20 < 2**12
assert sum(Q(9)**k/factorial(k) for k in range(22)) > 2**12
for m in [8,9,12,20,40]:
    r = m**4
    p = r + 10*m*m
    eta = Q((4*m+2*(p+1))*p**4,2**(12*m))
    assert eta < Q(1,16) and p >= 8*m
    assert (r+a)**2 <= Q(3,2)*r**2 and 2*p+1 < 8*r+3
    print('R',r,'old and new dimensions',8*r+3,2*p+1,'eta %.6g' % eta)
