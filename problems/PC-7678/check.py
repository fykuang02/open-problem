"""Exact integer incidence checks and short-cell moment calculations."""
from itertools import product
from collections import Counter
from fractions import Fraction as Q
from math import comb

def counts(a,K,m):
    w=(K+1)//2
    N=m*K
    z=0
    down=Counter()
    up=Counter()
    qsq=extra=0
    for x in product(range(w),repeat=m):
        gaps=[K+x[(j+1)%m]-x[j] for j in range(m)]
        if min(gaps)<=a:continue
        z+=1
        extra+=sum(max(g-2*a-1,0) for g in gaps)
        pos={K*j+K-w+xx for j,xx in enumerate(x)}
        for i in range(N):
            if i in pos:down[tuple(sorted(pos-{i}))]+=1
            elif all(min(abs(i-j),N-abs(i-j))>a for j in pos):
                up[tuple(sorted(pos|{i}))]+=1
    d=qsum=0
    for x in product(range(w),repeat=m-1):
        if any(K+y-u<=a for u,y in zip(x,x[1:])):continue
        d+=1
        q=sum(K+y-x[-1]>a and K+x[0]-y>a for y in range(w))
        qsum+=q
        qsq+=q*q
    assert qsum==z
    assert m*qsq==sum(x*x for x in down.values())
    assert extra==sum(x*x for x in up.values())
    assert all(x==1 for x in up.values())
    norm=Q(m*qsq+extra,z*m)
    kept=Q(z,d)
    assert kept<=norm
    if K==a+1:
        assert norm==1 and z==w and d==comb(w+m-2,m-1)
    if K==2*a-1:
        p,r=2,a
        for _ in range(2,m+1):p,r=r,a*r-p
        assert z==r
    return z,norm,kept

for a in range(2,8):
    for K in range(a+1,2*a):
        z,v,c=counts(a,K,4)
        if K in (a+1,2*a-1):
            print("alpha",a,"K",K,"Z",z,"variance/cell",v,
                  "captured/cell",c,"lost fraction",1-c/v)
print("Direct spin flips agree with the transfer counts for 21 four-cell chains.")

# K=2a-1. For given adjacent x,y, all path weights outside this pair
# are (T^(m-1))[y,x]. T is the all-ones matrix minus its (last,first) entry.
# For four cells this is a^2-1 - a*[y=last] - a*[x=first]
# plus [y=last]*[x=first]. Only x+2<y contributes to insertions.
for a in (8,32,128,512,2048):
    z=a**4-4*a*a+2
    d=a**3-2*a
    # Sum over three neighbors x1,x2,x3 of q^2.
    # Count endpoint defects separately and jointly.
    one=a*a-1
    both=a
    q2=a*a*d+2*(1-2*a)*one+2*both
    # The number of legal pairs when x1=first is a^2-1,
    # and x1=first, x3=last allows all a middle slots.
    assert a*d-2*one==z
    # Sum (y-x-2)_+ over all, one and two fixed endpoints.
    hits=(a*a-1)*comb(a-1,3)-2*a*comb(a-2,2)+a-3
    if a==8:assert counts(a,2*a-1,4)==(z,Q(q2+hits,z),Q(z,d))
    f=1-Q(z,d)/Q(q2+hits,z)
    print("alpha",a,"K",2*a-1,"variance/(4 alpha)",
          "%.8f"%float(Q(q2+hits,a*z)),"lost fraction","%.8f"%float(f))
