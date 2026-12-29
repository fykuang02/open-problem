"""A compressed finite-mode example with an actual off-diagonal minor."""
from fractions import Fraction as F
from itertools import combinations
g=[F(1,3),F(2,3),F(1,4),F(3,4)]
# Pick one mode in each of the two blocks, independently between blocks.
law={(i,j):g[i]*g[j] for i in (0,1) for j in (2,3)}
assert sum(law.values())==1
for i in range(4):
    assert sum(p for pair,p in law.items() if i in pair)==g[i]
for pair in combinations(range(4),2):
    assert law.get(pair,0)<=g[pair[0]]*g[pair[1]]
for v in ((1,1,1,1),(2,3,0,1),(1,0,0,0)):
    # Complement of a rank-one projection in the occupied basis.
    P=[[int(i==j)-F(v[i]*v[j],sum(x*x for x in v)) for j in range(4)] for i in range(4)]
    b=sum(P[i][i]*g[i] for i in range(4))
    S=sum(g[i]*g[j]*P[i][j]**2 for i in range(4) for j in range(4))
    minors={(i,j):2*(P[i][i]*P[j][j]-P[i][j]**2) for i,j in combinations(range(4),2)}
    assert min(minors.values())>=0
    assert sum(g[i]*g[j]*c for (i,j),c in minors.items())==b*b-S
    actual=sum(law.get(k,0)*c for k,c in minors.items())
    assert actual<=b*b-S
    print("Projected factorial moment",actual,"quasi-free bound",b*b-S)
for a in (F(7,10),F(4,5),F(1)):
    assert 3*(2-a)-5 < -1
assert 3*(2-F(2,3))-5 == -1
print("Large-radius integrability threshold checked")
