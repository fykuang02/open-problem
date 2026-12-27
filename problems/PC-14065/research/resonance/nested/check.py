"""Endpoint checks using exact rational arithmetic. Run with assertions on."""
from fractions import Fraction as F

nu=F(6595,10000)
sigma=2-2*nu
l0=6-8*nu
f=4*(1-nu)**2/(1+3*nu-2*nu**2)
lmax=(2*nu-1+f)/(F(1,2)+f)
gap=lmax-l0
a=gap/4
assert gap==4*(10*nu**3-29*nu**2+33*nu-12)/(6*nu**2-13*nu+9)
assert sigma-nu-3*a>F(3,1000)
assert (sigma-3*a)/nu>F(1004,1000)
assert F(2,25)*(1-sigma)>gap
assert F(1,20)*(1-sigma-2*a)>2*a
assert 4-6*nu-F(1,400)>0
assert l0>4*nu-2
for label,x in [("lambda max",lmax),("fast-spin saving",sigma-nu-3*a),
                ("spin frequency length exponent",(sigma-3*a)/nu),
                ("conditional power threshold",gap/(1-sigma))]:
    print(label, x, float(x))

# Check the signed preimage formula in static.md against explicit ordered sums.
def sgn(x):
    return (x>0)-(x<0)

L=6
weights=[F(1,7),F(4,7),F(2,7)]
ends=[(b,d) for b in range(1-L,1) for d in range(L,2*L)]
def probability(i,j):
    return F(sum(b<i<=d and b<j<=d for b,d in ends),len(ends))

from collections import defaultdict
direct=defaultdict(F)
for b,d in ends:
    for i in range(b+1,d+1):
        for j in range(i+1,d+1):
            for u,p in enumerate(weights):
                for v,q in enumerate(weights):
                    x,y=i+u,j+v
                    direct[min(x,y),max(x,y)]+=sgn(y-x)*p*q/len(ends)
for x in range(-L,2*L+3):
    for y in range(x+1,2*L+3):
        assert direct[x,y]==sum(p*q*sgn(y-x+u-v)*probability(x-u,y-v)
                                 for u,p in enumerate(weights) for v,q in enumerate(weights))
print("Ordered-pair smoothing coefficients passed.")
