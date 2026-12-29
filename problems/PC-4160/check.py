"""Small, exact checks of sparse disjoint-window feature identities."""
from itertools import product
from fractions import Fraction as F
from random import Random
r=Random(4160)
X=[(0,), (0,1), (0,2)]
total=0
last=0
for m in (2,3):
    B=range(-m,m+1)
    A=[(z,x) for z in B for x in X[:m]]
    H=sum(len(A)**p for p in range(2,m+1))
    # Demonstrate g(R)=floor(sqrt(R)), without allocating the gap in memory.
    lower=max(last+1,(total+H)**2)
    D=lower+2*(m+2)+1
    for p in range(2,m+1):
        shapes=set()
        values={}
        def spin_product(l):
            ans=1
            for i in l:
                if i not in values: values[i]=r.choice([-1,1])
                ans*=values[i]
            return ans
        windows=[[tuple(j*D+z+y for y in x) for z,x in A] for j in range(p)]
        direct=F(1)
        for window in windows:
            direct *= F(sum(spin_product(t) for t in window),len(window))
        expanded=0
        for parts in product(*windows):
            merged=set().union(*parts)
            assert len(merged)==sum(map(len,parts))
            left=min(merged)
            shape=tuple(sorted(z-left for z in merged))
            assert shape[-1]>=lower
            last=max(last,shape[-1])
            shapes.add(shape)
            expanded += spin_product(merged)
        assert direct==F(expanded,len(A)**p)
        total+=len(shapes)
        assert total**2<=lower
        print("stage",m,"power",p,"classes",len(shapes),"inner product",direct)
for k in (1,5,50):
    for j in range(-100,101):
        x=F(j,100)
        assert (x*(1-x*x)**k)**2<=F(1,2*k+1)
print("checked 603 missing-linear-term approximation errors")
