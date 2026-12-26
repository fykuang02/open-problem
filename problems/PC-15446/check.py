"""Rational integral enclosure and an exhaustive trail check. Python standard library."""
from fractions import Fraction as F
from itertools import combinations
from collections import defaultdict
from math import factorial

A=F(69,100)
c=F(21,10)
R=F(181,125)
def upper_exp(x):
    t=u=F(1)
    for n in range(1,19):
        t*=x/n
        u+=t
    return u+t*x/19/(1-x/20)

def pi_lower():
    def atan_lo(q,l):
        return sum(F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(l))
    return 16*atan_lo(5,8)-4*atan_lo(239,3)

def quadrature():
    # 1/sqrt(pi/2)<.797885, verified using Machin's identity
    const=F(797885,10**6)
    assert const**2*pi_lower()>2
    bound=0
    for j in range(6000):
        x2=F(j*j,10**6)
        # lower sums for cosh^2 and for exp
        t=H=F(1)
        for n in range(1,11):
            t*=4*A*x2/((2*n-1)*(2*n))
            H+=t/2
        t=E=F(1)
        for n in range(1,34):
            t*=x2/(2*n)
            E+=t
        f=const/(E*(c-1/H))
        bound+=-(-f.numerator*10**10//f.denominator)
    # Tail beyond 6, int_6^inf exp(-x^2/2) dx <= exp(-18)/6
    small=sum(F(18**j,factorial(j)) for j in range(35))
    assert small>10**7
    I=F(bound,10**13)+F(1,6*10**7)
    print('upper bound for I',float(I),'lower bound for h',float(1/I))
    assert 1/I>F(11,8)
    assert upper_exp(A)<F(1994,1000)
    assert F(1994,1000)*(c-F(11,8))<R
    assert F(1994,1000)*c<2*R**2
    print('limiting ratio',A*R)
    assert A*R<1

def trails():
    edges=list(combinations(range(6),2))
    counts=defaultdict(int)
    def step(v,mask):
        if v==1:
            counts[mask]+=1
        for i,(s,t) in enumerate(edges):
            if v in (s,t) and not mask>>i&1:
                step(s+t-v,mask|(1<<i))
    step(0,0)
    many=0
    for mask,n in counts.items():
        deg=[0]*6
        for i,(s,t) in enumerate(edges):
            if mask>>i&1:
                deg[s]+=1
                deg[t]+=1
        j=sum(d>=4 for d in deg[2:])
        assert n>=2**j
        many+=int(j>0)
    print('K6 connected boundary sets',len(counts),'with internal branching',many)

quadrature()
trails()
