from itertools import product
from math import hypot
def chi(t):
    x=min(1,max(0,2*t-1))
    return 1-x**3*(10-15*x+6*x*x)
def cost(L):
    f=lambda i,j:i*chi(hypot(i,j)/L)
    total=0.
    for i,j in product(range(-L-2,L+3),repeat=2):
        total+=sum((f(i+a,j+b)+f(i-a,j-b)-2*f(i,j))**2 for a,b in [(0,1),(1,0)])
    return total
for L in (12,24,48,96):
    v=cost(L)
    assert 1<v<2000
    print('radius',L,'axial curvature cost',round(v,3))
for x in product(range(-2,3),repeat=4):
    d,e,f,g=x
    if d+e==f+g:
        F=lambda k:7+5*k
        assert F(d)+F(e)==F(f)+F(g)
print('affine cancellation verified on sampled two-particle transitions')
