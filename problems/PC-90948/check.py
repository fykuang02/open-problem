from fractions import Fraction as F
from itertools import product
from math import sqrt

def weight(x,p):
    return F(1,2)*product_of([p if a!=b else 1-p for a,b in zip(x,x[1:])])
def product_of(xs):
    ans=1
    for x in xs: ans*=x
    return ans
def cols(x):
    y=(0,)+x+(0,)
    return [{a,b} for a,b in zip(y,y[1:])]
def flip(x,i,j):
    return x[:i]+tuple(1-u for u in x[i:j])+x[j:]
def W(m,p):
    return 4*p*(1-p)*sum((m-1-k)*p**(k-1) for k in range(1,m-1))
def B(m,p):
    return m+2+(m-2)*p*(1-p)
p=F(4,5)
for m in range(3,10):
    val=F(0)
    cnt=0
    for x in product(range(2), repeat=m):
        for i in range(1,m-1):
            for j in range(i+1,m):
                if any(x[k]==x[k-1] for k in range(i+1,j)):break
                y=flip(x,i,j)
                assert flip(y,i,j)==x
                assert sum(len(a^b) for a,b in zip(cols(x),cols(y)))==2
                h=weight(x,p)*weight(y,p)
                from math import isqrt
                q=F(isqrt(h.numerator),isqrt(h.denominator))
                assert q*q==h
                val+=q
                cnt+=1
    assert val==W(m,p)
    print(m,cnt,val)
p=F(99,100)
m=10000
# geometric summation, with the positive remainder dropped
lower=4*p*((m-2)-p/(1-p))/B(m,p)
assert lower>F(19,5)
print("strict lower ratio",lower)
