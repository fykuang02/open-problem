from itertools import product,combinations
from fractions import Fraction as F
ps=[p for p in product(range(1,6),repeat=4) if sum(p)==8]
for x in [(1,1,-1,-1),(1,-1,1,-1),(1,-1,-1,1)]:
    for p,q in combinations(ps,2):
        assert any((x[i]-x[j])*(p[i]*q[j]-p[j]*q[i]) for i,j in combinations(range(4),2))
print("Separated pairs per cluster",len(ps)*(len(ps)-1)//2)
p,q=(1,1,2,4),(3,3,1,1)
w=(1,3,5,2)
mean=lambda a,x: F(sum(i*j*k for i,j,k in zip(a,x,w)),sum(i*k for i,k in zip(a,w)))
mass=lambda a:sum(i*k for i,k in zip(a,w))
s=tuple(a+b for a,b in zip(p,q))
for x in product((-1,1),repeat=4):
    assert mean(s,x)==(mass(p)*mean(p,x)+mass(q)*mean(q,x))/mass(s)
print("Tilted component weights verified")
