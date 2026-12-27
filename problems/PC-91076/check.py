"""Rational certificate. Standard Python 3.9+ only."""
from math import isqrt, factorial
from fractions import Fraction as F
Q = 10**10
M = 600
R = F(53,20)

def weight(i):
    # round down Q * (1 - r^2)^(5/6)
    n = Q**6*(M*M-i*i)**5//M**10
    lo, hi = 0, Q+1
    while lo+1 < hi:
        mid = (lo+hi)//2
        if mid**6<=n:
            lo = mid
        else:
            hi = mid
    return lo

def values():
    # bins i-1 < M*r <= i, both i and j at least 1
    h = list(map(weight,range(M+1)))
    for i in range(1,M):
        s = Q
        for j in range(1,M):
            b = isqrt((M*M-i*i)*(M*M-j*j)*Q*Q)//(M*M+i*j)
            c = 0
            term = b
            for k in range(1,13):
                c += term//k
                term = term*b*b//(Q*Q)
            s = min(s,c*h[i]//(h[j-1]+1))
        yield s

def integral(i):
    # primitive of (1-x)^3 times the 12th Taylor polynomial of exp(Rx)
    x=F(i*i,M*M)
    return sum(R**k/F(factorial(k))*sum(c*x**(k+j+1)/(k+j+1)
                     for j,c in enumerate((1,-3,3,-1))) for k in range(13))

def exp_lower(x):
    return sum(x**k/factorial(k) for k in range(13))

total = prev = F()
for i,s in enumerate(values(),1):
    new = integral(i)
    y = F(s,Q)
    total += y*exp_lower(1-y)*(new-prev)
    prev = new

top = exp_lower(R)+R**13/factorial(13)/(1-R/14)
print(float(top/(R*R*total)))
assert 1000*top < 4986*R*R*total
