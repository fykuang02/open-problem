from fractions import Fraction as Q
from math import comb
for d in range(2, 101):
    exponent = Q(4, 3*d+1)
    assert exponent > Q(1,d) and exponent < 1
    assert (3*d+1)*exponent/2 == 2
# Test the exact concavity step on a nontrivial moment mixture.
a = [sum(Q(j,7)**k for j in (1,3,5,6))/4 for k in range(65)]
for m in range(12,65):
    for i in range(m//4,m//2+1):
        h = m//8
        assert a[i]**i * a[m-i]**(i-h) <= a[h]**i * a[m]**(i-h)
        assert sum((j+1)*a[j] for j in range(h+1)) >= Q(h*h,2)*a[h]
print('Slope inequality, partial sum bound and exponent checks passed.')
