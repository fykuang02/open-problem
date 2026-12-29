from itertools import product, combinations
from fractions import Fraction as F
from collections import Counter
for a,b in [(2,2),(3,3),(3,4),(4,5)]:
    law = Counter(tuple(v[i]*v[a+j] for i in range(a) for j in range(b))
                  for v in product((-1,1),repeat=a+b))
    assert len(law)==2**(a+b-1) and set(law.values())=={2}
    assert all(sum(v[i] for v in law)==0 for i in range(a*b))
    assert all(sum(v[i]*v[j] for v in law)==0 for i,j in combinations(range(a*b),2))
    assert all(v[0]*v[1]*v[b]*v[b+1]==1 for v in law)
    print('rows/cols',a,b,'fair pair moments verified, independent/product bits',a*b,a+b-1)
# Check the continuous pivot rule on an orthonormal rational example.
cols=[(F(3,5),0),(F(4,5),0),(0,F(5,13)),(0,F(12,13))]
ds=[abs(a*d-b*c) for (a,b),(c,d) in combinations(cols,2)]
w=[max(F(0),t-F(1,4)) for t in ds]
assert sum(t*t for t in ds)==1
assert sum(v/sum(w)/t*t for v,t in zip(w,ds) if v)==1
print('pivot cancellation checked',ds)
# Binary information bound checked directly for fair independent hidden bits
# seen through two binary symmetric channels at the same crossover rate.
from math import log
for err in (0.05,0.15,0.25,0.35):
    q=(1-2*err)**2
    u=(q/2)/(4-q/2)
    info=log(2)+err*log(err)+(1-err)*log(1-err)
    p=0.5
    pair=(1+q)/2
    div=pair*log(2*pair)+(1-pair)*log(2*(1-pair))
    assert info>=div and div>=u*log(1/p)-log(2)
    print('error, replica information, label information',err,round(div,7),round(info,7))
