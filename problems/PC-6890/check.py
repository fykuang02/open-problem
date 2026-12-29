"""Exact Fourier cancellation and Hermite tests."""
from math import factorial as fact, comb
from fractions import Fraction as Q
from collections import Counter

def gauss(m):
    if m%2:return 0
    return fact(m)//(2**(m//2)*fact(m//2))
def H(n):
    return Counter({n-2*j:(-1)**j*fact(n)//(fact(n-2*j)*fact(j)*2**j) for j in range(n//2+1)})
def add(h,g,q):
    w=h.copy()
    for i,v in g.items():w[i]+=q*v
    return w
def dot(h,g):
    return sum(a*b*gauss(i+j) for i,a in h.items() for j,b in g.items())
for k in range(1,11):
    n=2*k+1
    c=Q(gauss(n+1),fact(n))
    h=add(H(1),H(n),-c)
    assert dot(h,{n:1})==0 and dot(h,{1:1})==1
    a=Counter()
    for j,b in h.items():
        a[j+1]+=b
        if j:a[j-1]-=j*b
    assert a==add(H(2),H(n+1),-c)
    # Constant Fourier coefficient via Laurent powers
    const=[(-1)**(k+j)*comb(k,j)*2**(k-j)*sum(
            Q(comb(j,m),2) for m in range(j+1) if abs(j-2*m)==k)
           for j in range(k+1)]
    assert const==[0]*k+[1]
    print('n',n,'Hermite coefficient',str(c),'noise factor',str(1+n*c*c*fact(n)))
