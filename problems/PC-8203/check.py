"""Exact tilted matrix and mean-current checks. Uses fractions only."""
from itertools import product
from fractions import Fraction as F
from math import factorial
from random import Random


def Z(n,a,b):
    if n==0:return F(1)
    return sum(p*factorial(2*n-p-1)//(factorial(n)*factorial(n-p)) *
               sum(a**(-k)*b**(k-p) for k in range(p+1)) for p in range(1,n+1))


def law(x,s):
    return product_val(p if bit else 1-p for p,bit in zip(s,x))


def product_val(xs):
    r=F(1)
    for x in xs:r*=x
    return r


def verify(n,a,b):
    rng=Random(n)
    z=[F(rng.randrange(1,6),rng.randrange(1,6)) for i in range(n)]
    z.append((1-a)*(1-b)/(a*b)/product_val(z))
    rho=[(1-b)/(1-b+b*product_val(z[k:])) for k in range(1,n+1)]
    xs=list(product((0,1),repeat=n))
    residual={x:F(0) for x in xs}
    for x in xs:
        w=law(x,rho)
        for i in range(n+1):
            if i>0 and not x[i-1] or i<n and x[i]: continue
            y=list(x)
            if i>0:y[i-1]=0
            if i<n:y[i]=1
            rate=a if i==0 else b if i==n else 1
            residual[x]-=rate*w
            residual[tuple(y)]+=rate*w*z[i]
    for x in xs: assert residual[x]==(1-a-b)*law(x,rho)
    return len(xs)


if __name__=="__main__":
    count=0
    for a,b in [(F(2,3),F(4,5)),(F(1,5),F(1,4)),(F(2,3),F(1,3))]:
        for n in range(1,9):
            count+=verify(n,a,b)
            if a+b==1:assert Z(n-1,a,b)/Z(n,a,b)==a*b
            if n>=3:
                s=sum(F(n*(n-p),(2*n-p-1)*(2*n-p-2))*
                      (p*factorial(2*n-p-1)//(factorial(n)*factorial(n-p)))*
                      sum(a**(-k)*b**(k-p) for k in range(p+1))
                      for p in range(1,n+1))
                assert s==Z(n-1,a,b)
    print("PASS",count,"tilted vector entries, three rate pairs, lengths 1 through 8")
    print("PASS normalized current ratios, lengths 3 through 8")
