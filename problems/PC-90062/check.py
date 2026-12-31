from fractions import Fraction as F
from math import comb, factorial
def beta(a,b):
    return F(factorial(a)*factorial(b),factorial(a+b+1))
def mom(d,j):
    return F(1,comb(d+j-1,j))
def coeff(m,l,j):
    return (-1)**j*comb(l,j)**2*mom(m-1,j)
for m in (2,4,9,16,257):
    for l in range(1,10):
        for s in range(l):
            val = sum(coeff(m,l,j)*beta(l-j+s,m-2+j) for j in range(l+1))
            assert val == 0
        for u in range(11):
            t=F(u,10)
            val=sum(coeff(m,l,j)*t**(l-j)*(1-t)**j for j in range(l+1))
            for k in range(1,l+1):
                assert abs(val) <= sum(comb(k,j)*t**(k-j)*(1-t)**j*mom(m-1,j) for j in range(k+1))
    print('M',m,'orthogonality and domination checked through order 9')
