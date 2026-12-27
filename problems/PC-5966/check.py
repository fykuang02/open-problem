"""Independent spin rotations and a clipped-pixel occupancy test."""
import math
from collections import defaultdict
import numpy as np
from scipy.linalg import expm
from scipy.stats import binom, poisson

c, dark = 2., 1.25
R = math.ceil(2*math.sqrt(c+dark))
M = 2*R+1
kap = 1/(64*M*M)
a = math.sqrt(kap)/4
for N in [8,20,48]:
    n,eta = N//2,1-c/N
    k = np.arange(N+1)
    def g(v,h):
        t = np.arange(v+1)
        return float(binom.pmf(t,v,eta)@poisson.sf(h-t-1,dark))
    def p(j):
        t = np.arange(n)
        return float(binom.pmf(t,n-1,eta)@poisson.pmf(j-t,dark))
    mu = (n-1)*eta+dark
    j = max(range(math.floor(mu-R),math.ceil(mu+R+4*M)+1),key=lambda x:p(x)-p(x+1))
    response = np.array([g(v,j+2) for v in k])
    curv = response[n-1]+response[n+1]-2*response[n]
    assert abs(curv-eta**2*(p(j)-p(j+1)))<1e-12 and curv >= kap
    # One fully overlapping temporal mode.
    J = np.diag(np.sqrt(k[1:]*(N+1-k[1:]))/2.,-1)
    A = J-J.T
    for u in (a,1.5*a,2*a):
        v = expm(A*u/N)[:,n]
        prob = response@(v*v)
        dp = 2*response@(v*(A@v))
        assert dp >= kap*N*u/12
        assert dp**2/(prob*(1-prob)) >= kap**3*N**2/576
    d = 0
    while math.factorial(d+1)<256*M*M*N:
        d += 1
    print('N',N,'threshold',j+2,'pixel resolution',d,'curvature',format(curv,'.6f'))
# Exact occupancy recursion for N=8 bins and photons, cap 3.
N = 8
states = {(0,)*N:1}
for _ in range(N):
    new = defaultdict(int)
    for x,weight in states.items():
        for j in range(N):
            t = list(x)
            t[j] += 1
            new[tuple(sorted(t))] += weight
    states = new
count = sum(v for x,v in states.items() if max(x)>3)
assert count*math.factorial(4) <= N**(N+1)
print('clipping union bound checked against',N**N,'assignments')
