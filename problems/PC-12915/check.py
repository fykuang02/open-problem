"""Finite algebra and geometry checks for the strip argument."""
from fractions import Fraction as F
from itertools import combinations, permutations

# Compare the directed and undirected jump kernels at every nontrivial
# restart state in an asymmetric finite geometry.
V=[(0,0),(1,2),(-1,4),(4,1),(6,6),(3,-3)]
def rates(edges):
    for x,y in edges:
        L=sum(abs(i-j) for i,j in zip(x,y))
        yield x,y,F(1,L**6)
un=list(rates(combinations(V,2)))
dr=list(rates(permutations(V,2)))
count=0
for n in range(1,len(V)):
    for A in combinations(V,n):
        u={z:0 for z in V if z not in A}
        w=u.copy()
        for x,y,r in un:
            if x in A and y not in A:
                u[y]+=r
            if y in A and x not in A:
                u[x]+=r
        for x,y,r in dr:
            if x in A and y not in A:
                w[y]+=r
        assert u==w
        count+=1
print("matching finite restart kernels",count)

for K in (24,31,42,121):
    for L in range(1,200):
        R=K*L
        assert F(R,3)-F(R,12)>=F(R,4)
        assert R-2*L-F(2*R,3)>=F(R,4)
        assert 2*L<=F(R,4)
        assert R-L>2*L
print("guard inequalities",4*199)

for i in range(1,100):
    sigma=F(i,100)
    alpha=4+sigma
    assert (sigma+4-alpha)==0
    # For M=2^256 the scale factor (4M)^sigma/M is below 1.
    assert 258*sigma<256
    # b=2^-101 makes 2 b^sigma < 1.
    assert 101*sigma>1
    alpha=5+F(i,10)
    assert -1+(1+4-alpha)==-(alpha-4)
    assert (2/(alpha-4))/2<1
print("exponent checks",198)
