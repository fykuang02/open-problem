"""Exact sanity checks for PC-5357, standard library only."""
from fractions import Fraction as Q
from itertools import product

# Geometric one-site probabilities for 0, 1 and >=2.
p = (Q(1,2), Q(1,4), Q(1,4))
dir0 = drift2 = Q()
for a in product(range(3), repeat=5):
    prob = Q(1)
    for v in a:
        prob *= p[v]
    drift = Q()
    for j,change in enumerate([1,-2,1],start=1):
        out = int(a[j] >= 2)
        back = int(min(a[j-1],a[j+1]) >= 1)
        drift += Q(change,2)*(out-back)
        dir0 += prob*Q(change**2,4)*(out+back)
    drift2 += prob*drift**2
    assert abs(drift) <= 2
assert dir0 == Q(3,4) and drift2 <= 4
print("one-site Dirichlet form",dir0,"exact squared drift norm",drift2)
print("defect bound with crude drift",dir0**2/(dir0+4))
assert dir0**2/(dir0+4) > Q(1,10)
assert Q(192*256,8*81)<76 and 7**4>1520
assert 156**2>304*80 and Q(39,20)/32>Q(1,17)
# The three polynomial second derivatives have absolute maximum 8 on [-1,1].
# The nonzero interior stationary points use z^2=1/5 for both h1 and h2.
assert Q(64,5)<64 and abs(2-24*Q(1,5)+30*Q(1,25))<=8
for m in range(1,129):
    def w(i):
        return max(m*m-i*i,0)**2  # m^4 times the bump
    norm = sum(w(i)**2 for i in range(-m,m+1))
    assert 256*norm >= 81*m**9
    for j in range(3):
        def f(i):
            return i**j*w(i)
        energy = sum((f(i-1)-2*f(i)+f(i+1))**2 for i in range(-m,m+1))
        assert energy*m**(4-2*j) <= 8*76*norm
print('All three discrete second-difference estimates passed for M = 1,...,128.')
print('Constants verified. No power-law assumption or exponent fit.')
