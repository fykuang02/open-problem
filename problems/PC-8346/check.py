"""Exact shell sums, finite propagation and a median optimization check."""
from itertools import combinations
from math import comb, floor
from fractions import Fraction as F
import numpy as np
from scipy.linalg import expm

rng = np.random.default_rng(8346)
def instance(n,edges):
    bonds = rng.choice([-28,-19,-13,-8,8,13,19,28],len(edges))
    return [sum(int(w)*(1-2*((s>>i ^ s>>j)&1)) for w,(i,j) in zip(bonds,edges))
            for s in range(1<<n)]

for n,edges in [(10,[(i,j) for i in range(5) for j in range(5,10)]),
                (6,list(combinations(range(6),2)))]:
    for _ in range(12):
        E = instance(n,edges)
        root, e = E.index(min(E)), -min(E)
        for eps in [F(1,200),F(1,100),F(1,5),F(1,2)]:
            d = 2*(floor(eps*e/2)+1)
            g = 1
            for j in range(1,n//2):
                vals = [en+e for s,en in enumerate(E) if (s^root).bit_count()==j]
                assert sum(vals)==4*e*comb(n-2,j-1)
                g += max(0,comb(n,j)-sum(vals)//d)
            assert sum(en+e<d for en in E) >= 2*g
    print('N',n,'twelve degree-five samples, four cutoffs each, shell tests passed')
# One small closed continuation at the last realization.
D = np.diag(np.array(E,dtype=float)/28)
X = np.zeros_like(D)
for s in range(len(E)):
    for i in range(n):
        X[s,s^(1<<i)] = 1
eps = F(1,100)
d = (floor(eps*e/2)+1)/14
a = d/(4*n)
K = D-a*X
l,V = np.linalg.eigh(K)
P = V[:,l<=-e/28+d/4]
fail = (np.array(E)+e)/28 >= d-1e-12
U = np.eye(len(E))
for b in np.linspace(a,0,6):
    U = expm(-.37j*(D-b*X))@U
assert np.linalg.norm(U.conj().T@D@U-K,2) <= n*a+1e-11
p = np.linalg.norm((U@P)[fail,:],2)**2
assert p <= (n*a/(d-d/4))**2+1e-11
print('closed propagation operator and leakage bounds passed')
for _ in range(1000):
    fs,fl = rng.uniform(.1,.999,(2,17))
    k = rng.uniform(1,10)
    win = np.median(-k/np.log(fl)) <= np.median(-1/np.log(fs))
    assert win == (np.median(fs) >= np.median(fl)**(1/k))
print('1000 median comparisons passed')
