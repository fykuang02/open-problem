"""Exact dyadic strip checks for several exponents, using illustrative tile sizes."""
from fractions import Fraction as Q
for p in (Q(1),Q(3,2),Q(2)):
    # Even i makes the distances integral. The outer boundary already
    # rules out every ancestor and the inner margin guarantees clearance.
    a=64
    count=0
    for j in range(30,61,2):
        n=1<<j
        W=a*(1<<(j//2))
        for i in range(2,1+int(Q(j)/(2*p)-4),2):
            u=1<<i
            d=a*(1<<int(p*i))
            lo=5*d//4
            hi=3*d//2
            assert lo//u*u>=d
            assert hi+u<W-d
            assert n//8-u>=d
            assert hi+1<2*d
            count+=1
    print("p",p,"strip checks",count)
