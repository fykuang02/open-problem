from math import comb
from fractions import Fraction as F
from itertools import combinations
for M in range(28):
    for j in range(M+1):
        integral=comb(M,j)*sum(F((-1)**r*comb(M-j,r),j+r+1) for r in range(M-j+1))
        assert integral==F(1,M+1)
print("binomial beta integrals",sum(range(1,29)))
L=4
count=0
for S in combinations(range(16),8):
    w=[[int(y*L+x in S) for x in range(L)] for y in range(L)]
    d=sum(min(sum(row),L-sum(row)) for row in w)
    if d<L/8:
        assert sum(row[0] for row in w)==L//2
        assert any(w[y][0]!=w[y-1][0] for y in range(L))
    for x in range(L):
        for y in range(L):
            z=(y+1)%L
            if w[y][x]!=w[z][x]:
                def count3(a,b):
                    return w[a][x-1]+w[a][(x+1)%L]+w[(2*a-b)%L][x]
                assert abs(4*(count3(y,z)-count3(z,y)))<=12
    count+=1
print("half-filled configurations",count)
