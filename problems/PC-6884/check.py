from itertools import product
from fractions import Fraction as F
# Intervals centered on a finite grid, true value zero.
h=(1,2,4,8)
count=0
for t in product(range(-4,5),repeat=4):
    lo,hi=-10,10
    for a,b in reversed(list(zip(t,h))):
        l=max(lo,a-b)
        u=min(hi,a+b)
        if l>u:
            break
        lo,hi=l,u
    for j in range(4):
        if all(abs(t[i])<=h[i] for i in range(j,4)):
            assert abs(F(lo+hi,2))<=2*h[j]
    count+=1
print('tested intervals',count)
from math import comb
for n in range(1,121):
    prob=sum(comb(n,j)*7**(n-j) for j in range((n+1)//2,n+1))
    assert prob**2*2**n<=8**(2*n)
print('checked worst-case binomial majorants through 120 blocks')
