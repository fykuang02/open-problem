import math
from itertools import combinations,product
from fractions import Fraction as F
n=5
lab=list(combinations(range(n),2))
signs=list(product((1,-1),repeat=n))
l=F(1,3)
rows=[[math.prod(s[i] for i in a) for a in lab] for s in signs]
mat=[[F(0) for _ in lab] for _ in lab]
for x,rx in zip(signs,rows):
    for y,ry in zip(signs,rows):
        w=math.prod((1+l*a*b)/4 for a,b in zip(x,y))
        for i,a in enumerate(rx):
            for j,b in enumerate(ry):
                mat[i][j]+=w*a*b
assert all(v==l**2*(i==j) for i,r in enumerate(mat) for j,v in enumerate(r))
print("weight-two correlation matrix",len(lab),"diagonal",mat[0][0])
for d in range(4):
    spaces={0}
    for _ in range(d):
        spaces|={a^(1<<i) for a in spaces for i in range(n)}
    assert len(spaces)==sum(math.comb(n,j) for j in range(d+1))
for logN in (90,120,240,480):
    margin=math.log(16/90)-1+.125*logN-math.log(logN)
    assert margin>0
    print("log N",logN,"factorial margin",round(margin,5))
