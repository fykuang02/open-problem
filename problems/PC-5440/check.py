from functools import lru_cache
from math import comb,factorial
from fractions import Fraction as F
def cat(n):
    return comb(2*n,n)//(n+1)
@lru_cache(None)
def match(n):
    if not n:return ((),)
    return tuple(((0,j),)+tuple((a+1,b+1) for a,b in x)+
                 tuple((a+j+1,b+j+1) for a,b in y)
                 for j in range(1,n,2) for x in match(j-1) for y in match(n-1-j))
checks=0
for n in range(1,9):
    cnt={}
    for diagram in match(2*n):
        for i,j in diagram:
            cnt[i,j]=cnt.get((i,j),0)+1
    for i in range(2*n):
        for j in range(i+1,2*n,2):
            k=(j-i-1)//2
            assert cnt[i,j]==cat(k)*cat(n-k-1)
            checks+=1
    for k in range(n+1):
        s=sum(F(1,factorial(i)*factorial(2*k-i)) for i in range(2*k+1))
        assert s==F(2**(2*k),factorial(2*k))
    # Semicircle even moments at a=1 via integration-by-parts ratio.
    assert F(cat(n),cat(n-1))==F(4*n-2,n+1)
print("Fixed marked arcs checked:",checks)
print("Glued interval volumes and semicircle moment ratios passed.")
