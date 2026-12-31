"""Rational enclosures, using natural logarithms before the final division."""
from fractions import Fraction as F

def log1m(x,m=24):
    y=-sum(x**k/k for k in range(1,m+1))
    return y-x**(m+1)/((m+1)*(1-x)),y

def val(q,n=16):
    # Series after the Jacobi product. The second omitted tail has
    # m(m+1)/2 >= m, m>=1, and 1-q^m >= 1-q.
    lo=hi=F(0)
    for i in range(1,n+1):
        a,b=log1m(q**i)
        z=2*(-1)**(i+1)*q**(i*(i+1)//2)/(i*(1-q**i))
        lo+=a+z
        hi+=b+z
    e=3*q**(n+1)/(1-q)**2
    return lo-e,hi+e

a,b=val(F(1,4))
c,d=val(F(4,21))
x,y=log1m(F(1,2),60)
low,high=(a-d)/(-x),(b-c)/(-y)
assert F('0.1015029') < low <= high < F('0.101503')
print("D, outward decimal bounds with scale 10^10:",low*10**10//1,high*10**10//1+1)
