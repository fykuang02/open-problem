from math import comb, sqrt, ceil
from fractions import Fraction as F

for k in (16,32,64,128,256):
    p=F(1,8)
    b=[comb(k,j)*p**j*(1-p)**(k-j) for j in range(k+1)]
    assert sum(b)==1
    b=[0]+b+[0]
    for j in range(k+2):
        r=int(3*sqrt(k))
        w=sum(b[max(0,j-r):j+r+1])
        assert b[j]*sqrt(k)+abs(b[j+1]-b[j])*k<=20*w
print("finite binomial windows tested including both support edges")
for t in range(5,15):
    M=2**t
    for a in (M-16,2*M-18):
        for b in (M-16,2*M-18):
            assert 2*M<=a+b+16+16<4*M
print("shifted dyadic endpoint cases passed")
for a,b in ((1,1),(2,4),(3,7)):
    v=[(x,y) for x in range(a+1) for y in range(b+1) if x in (0,a) or y in (0,b)]
    n=len(v)
    means=[F(sum(p[i] for p in v),n) for i in range(2)]
    rg=sum((p[i]-means[i])**2 for p in v for i in range(2))/n
    marked=2*sum((p[i]-q[i])**2 for p in v for q in v for i in range(2))
    assert marked==4*n*n*rg
print("rooted marked gyration normalization passed")
