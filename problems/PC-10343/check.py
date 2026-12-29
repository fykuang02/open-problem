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
