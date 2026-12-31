from math import isqrt
from itertools import accumulate
from bisect import bisect_right
W=4096
squares=[x*x for x in range(1,isqrt(W)+1,2)]
def costs(j):
    a=list(squares) if j==1 else []
    for d in range(2,W//4+1):
        good=(d%8 in (0,1,4) and isqrt(d)**2!=d) if j==1 else d%8==2
        if good:
            for z in squares:
                if z+4*d<=W:
                    a.extend([z+4*d]*2)
    a.sort()
    assert len(a)>=471 and a[470]<W
    return [0]+list(accumulate(a))
A,B=costs(1),costs(2)
def high(n):
    return n-4-max(bisect_right(S,n*(n-1))-1 for S in (A,B))
for low,up,H in [(49,79,11),(39,91,10)]:
    m=min(high(n) for n in range(low,up+1,2))
    assert m>=H
    print("odd orders",low,up,"high degree count at least",m)
for n in [143,145]:
    diff=min(S[n-3] for S in (A,B))-n*(n-1)
    print("cost surplus at order",n,"retaining n-3:",diff)
    assert diff>0
gaps=[B[n-3]-n*(n-1) for n in range(11,460,2)]
assert min(gaps)>0 and B[461-3]<=461*460
print("minimum list 2 surplus through 459:",min(gaps))
assert min(min(S[n-1] for S in (A,B))-n*(n-1) for n in range(11,154,2))>0
assert min(B[n-1]-n*(n-1) for n in range(11,472,2))>0
print("regular case passed through 153, sparse regular case through 471")
