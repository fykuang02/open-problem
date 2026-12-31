"""Check the clock graph and the uniform block deviation bound."""
from fractions import Fraction as F
from itertools import product
for m in range(2,13):
    for s in product((0,1),repeat=m):
        wall = lambda z:sum(x<y for x,y in zip(z,z[1:]))
        moves=[]
        for i in range(m):
            if (i==0 or s[i-1]) and (i==m-1 or not s[i+1]):
                t=s[:i]+(1-s[i],)+s[i+1:]
                assert wall(s)==wall(t)
                moves.append(sum(t))
        if not wall(s):
            assert sorted(moves)==[k for k in (sum(s)-1,sum(s)+1) if 0<=k<=m]
for r in range(10,101):
    # A worst open interval of length r/2 contains at most ceil(r/2) integers.
    e=(r+1)//2
    assert 1-F(e,r+1)>=F(2,5)
for m in range(3,66):
    p=[F(2,3)]+[F(1,m*m*(m-1))]*(m-1)+[F(1,3)-F(1,m*m)]
    assert min(p)>0 and sum(p)==1
    assert min(a*b/(a+b) for a,b in zip(p,p[1:]))>=min(p)/2
print("clock transitions 2..12, block counts 10..100, weighted paths 3..65 verified")
