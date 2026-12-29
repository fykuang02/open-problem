from itertools import product,combinations
from fractions import Fraction as F
from math import comb
# Torus of 9 sites, contact if cyclic distance is 0 or 1.
for n in (3,4,5):
    edges=list(combinations(range(n),2))
    p=F(3,9)
    close=lambda x,y:(x-y)%9 in (0,1,8)
    b=F(sum(close(i,j) for i,j in product((-1,0,1),repeat=2)),9)
    vals=[sum(close(x[i],x[j]) for i,j in edges)
          for v in product(range(9),repeat=n-1) for x in [(0,)+v]]
    mu=len(edges)*p
    moments=[sum((s-mu)**k for s in vals)/len(vals) for k in (1,2,3)]
    var=mu*(1-p)
    triangle=6*comb(n,3)*(p*p*b-p**3)
    assert moments==[0,var,var*(1-2*p)+triangle]
    print('n, mean, variance, independent third cumulant, triangle term',n,mu,var,var*(1-2*p),triangle)
