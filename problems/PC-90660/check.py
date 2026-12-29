"""Check the occupation and cosine bookkeeping in a small canonical system."""
from fractions import Fraction as F
from itertools import combinations, product
from math import prod
m = 3
modes = list(product((1,2),repeat=3))
w = {k:F(100-sum(i*i for i in k),100) for k in modes}
W = sum(w.values())
e = [sum(prod(w[i] for i in ss) for ss in combinations(modes,j)) for j in range(m+1)]
for j in range(1,m+1):
    assert j*e[j] >= (W-j+1)*e[j-1]
for j in (1,2):
    for occ in combinations(modes,j):
        num = sum(prod(w[i] for i in ss) for ss in combinations(modes,m) if set(occ)<=set(ss))
        assert num <= prod(w[i] for i in occ)*e[m-j]
for occ in combinations(modes,m):
    coeff = {}
    for mode in occ:
        for mask in product((0,1),repeat=3):
            proj=tuple(x*y for x,y in zip(mask,mode))
            coeff[proj]=coeff.get(proj,0)+(-1)**sum(mask)
    assert coeff.pop((0,0,0)) == m
    for k,c in coeff.items():
        count=sum(all(not a or a==b for a,b in zip(k,mode)) for mode in occ)
        assert c==(-1)**sum(bool(i) for i in k)*count
print("56 determinants and all projected sine-density coefficients passed")
for x,y in product([F(j,8) for j in range(13)],repeat=2):
    assert 2*(y**3-x**3)-3*x*(y*y-x*x)==(y-x)**2*(2*y+x)
    if x:
        assert x**3*(1/x)**F(3,1)==1
print("169 two-direction entropy identities including zero passed")
