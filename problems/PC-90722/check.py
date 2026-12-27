from fractions import Fraction as F
from math import comb, log
from itertools import product
for a,b in product(range(1,30),repeat=2):
    W=F(a,b+1)
    assert F(comb(a+b,b+1),comb(a+b,b))==W
    Q=F(a*(a-1),(b+1)*(b+2))
    assert F(comb(a+b,b+2),comb(a+b,b))==Q
    assert W*W-Q==F(a*(a+b+1),(b+1)**2*(b+2))
print("841 shell identities OK")
# Exact test of the sharp chord error for unit lattice second differences >= -1.
for n in range(2,60):
    for k in range(1,n):
        assert F(-k*k,2)==F(k,n)*F(-n*n,2)+F(k*(n-k),2)
print("discrete chord and sign OK")
# Enumerate all rooted square-lattice walks to check the avoidance normalization.
counts=[0]*11
def walk(z,seen):
    counts[len(seen)-1]+=1
    if len(seen)<11:
        for t in (1,-1,1j,-1j):
            if z+t not in seen: walk(z+t,seen|{z+t})
walk(0,{0})
assert counts==[1,4,12,36,100,284,780,2172,5916,16268,44100]
for n in range(1,6):
    q=F(counts[2*n],counts[n]**2)
    print("n",n,"avoidance",q)
    beta=11/32; D=1.7; H=beta*log(2)-log(D)
    def h(j): return log(counts[j])-j*log(2.65)-beta*log(j)-H
    assert abs(2*h(n)-h(2*n)+log(q)+beta*log(n)-log(D))<1.e-12
