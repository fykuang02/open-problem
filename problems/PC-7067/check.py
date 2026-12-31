from itertools import product
from fractions import Fraction as F
for n in (4,6,8,10,12):
    words=list(product(range(2),repeat=n))
    def energy(a,w):
        return sum(w[2*i+j] for i,j in zip(a,a[1:]+a[:1]))
    # Unique minimizing loop 00 even though the minimum bond is 01.
    stable=[energy(a,[0,-2,5,1]) for a in words]
    assert stable.count(0)==1 and min(stable)==0
    assert all(energy(a,[0,1,2,1])==b for a,b in zip(words,stable))
    ref=(0,1)*(n//2)
    en=[energy(a,[1,0,0,2]) for a in words]
    dist=[sum(i!=j for i,j in zip(a,ref)) for a in words]
    assert en.count(0)==2
    u=min(F(b,n-d) for b,d in zip(en,dist) if b>0 and d<n)
    spec=sorted(b+u*d for b,d in zip(en,dist))
    assert spec[0]<spec[1]==spec[2]
    print("L",n,"field",u,"gap at rank 2",spec[2]-spec[1])
