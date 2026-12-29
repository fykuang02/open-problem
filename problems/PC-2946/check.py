"""Check quotient characters and projection factors on small instances."""
from itertools import product, combinations
from math import comb, exp, log
from random import Random
from fractions import Fraction as F

gen = Random(2946)
J = {(i,j): gen.randrange(-10**10,10**10) for i,j in combinations(range(12),2)}
states = {}
for n in range(2,13):
    best = None
    ties = 0
    for t in product((-1,1),repeat=n-1):
        s = (1,)+t
        E = sum(J[i,j]*s[i]*s[j] for i,j in combinations(range(n),2))
        if best is None or E>best:
            states[n] = s
            best, ties = E, 1
        elif E==best:
            ties += 1
    assert ties==1
for M in range(2,9):
    for harmonic in (False,True):
        weights = {n: F(1,n) if harmonic else F(1) for n in range(M,13)}
        norm = sum(weights.values())
        freq = {a: F(0) for a in product((-1,1),repeat=M-1)}
        for n,w in weights.items():
            freq[states[n][1:M]] += w/norm
        import math
        fourier = 0
        for k in range(2,M+1,2):
            for S in combinations(range(M),k):
                fourier += sum(w*math.prod(states[n][i] for i in S) for n,w in weights.items())**2/norm**2
        assert fourier == len(freq)*sum(x*x for x in freq.values())-1
        assert sum(abs(x-F(1,len(freq))) for x in freq.values())**2 <= fourier
print('14 exact quotient Parseval checks on nested integer-bond instances')
count = 0
for n in range(3,61):
    for m in range(2,n):
        for v in range(3,n+1):
            rho = F(comb(m-2,v-2),comb(n-2,v-2))
            assert rho <= F(m,n)
            assert float(rho) <= exp(-(1-m/n)*(v-2))+1e-14
            count += 1
print('projection checks',count)
for n in (100,1000,10000):
    s = sum(min(1,n**(-8/15)*(n/i)**2) for i in range(1,n))
    print(n, 'clipped sum / n^(11/15)', round(s/n**(11/15),6))
