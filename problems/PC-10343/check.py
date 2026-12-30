from fractions import Fraction as Q
from collections import Counter
for i in range(11):
    R=2**i
    for j in range(3*R+1):
        w=2*max(0,1-Q(j,2*R))-max(0,1-Q(j,R))
        assert 0<=w<=1 and (j>R or w==1)
    for a in (1,2,32):
        for b in (Q(1,7),Q(1,R),Q(1,R**2)):
            x2=min(Q(1,4*R**2),b/(R*a))
            y2=min(Q(1,16*R**2),b/(2*R*a))
            assert y2<=x2/2<9*x2/16
            assert R*a*x2<=b
for h in range(1,129):
    m=(h+1)//2
    C=Counter(i-j for i in range(m) for j in range(m))
    assert sum(C.values())==m*m and len(C)<=h
    assert all(C[j]==m-abs(j) for j in C)
print("11 cutoff scales, 99 band pairs, 128 triangle lengths passed")

# Dyadic log arithmetic, beta=delta=1/4.  n is log2 N_j.
# y is log2 N_(j+1). For j^8, bit_length-1 gives floor(log2).
from math import log2
n=12
for j in range(1,9):
    y=6*n-((j**8).bit_length()-1)
    assert y>=2*n
    # The next mass w satisfies 2^(-delta) j^2 <= w N_j^a <= j^2.
    assert -.250001 < (6*n-y)/4-2*log2(j) < 1.e-6
    # log2 of the two bounds used to sum (7), meeting at h=(7n+y)/8
    h=(7*n+y)/8
    assert h-7*n/4==y/4-h and h-7*n/4<=-n/8+.125
    # Check the entire first three blocks directly.
    if j<=3:
        part=sum(2.**min(y/4-m,m-7*n/4) for m in range(n,y))
        assert part<=4*2.**(h-7*n/4)
        q=sum(2.**(y/4-1.5*m) for m in range(n,y))
        assert q<=2./j**2
    n=y
print("8 dyadic spike recursions, 3 full block comparisons passed")
