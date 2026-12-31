"""Check the buffered conditional-product identity by exact enumeration on a ring."""
from fractions import Fraction as Q
from itertools import product
from collections import defaultdict
# Interior edges 0,1 and 5,6 have no interactions across the buffer.
groups = defaultdict(list)
for x in product(range(2),repeat=10):
    if any(a*b for a,b in zip(x,x[1:]+x[:1])):
        continue
    exterior=tuple(x[i] for i in (2,3,4,7,8,9))
    u=tuple(1-x[i-1]-x[i] for i in range(10))
    w=2**sum(x)*3**sum(u[i-1]*u[i] for i in range(10))
    groups[exterior].append((w,u[1],u[6]))
for a in (Q(1,2),Q(3,2)):
    for rows in groups.values():
        def E(i,j):
            return sum(w*a**(i*r+j*s) for w,r,s in rows)/sum(w for w,r,s in rows)
        assert E(1,1)==E(1,0)*E(0,1)
    print("activity",a,"exteriors",len(groups),"factorization verified")
