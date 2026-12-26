"""Independent score and derivative projections for a Gaussian square."""
import math
from itertools import product
from scipy.special import erfc, eval_hermitenorm
from scipy.integrate import quad
from functools import lru_cache

for k in range(1,7):
    count=0
    for a in product(range(8),repeat=4):
        if not a[0] or sum(a)<2: continue
        n=sum(a)
        D=n-1
        S=sum(x>0 for x in (a[0]-1,*a[1:]))
        H=sum(x for x in a if x>k)
        assert max(D-k*S,0)*n<=H*D
        count+=1
    print("K and checked marked multiplicities",k,count)

def integrate(f):
    return quad(f,0,13,epsabs=2.e-13,epsrel=2.e-13)[0]
def dens(x):
    return math.sqrt(2/math.pi)*math.exp(-x*x/2)
def P(k,x):
    return eval_hermitenorm(k,x)/math.sqrt(math.factorial(k))
def tail(k,x):
    if k==0:return erfc(x/math.sqrt(2))
    return dens(x)*P(k-1,x)/math.sqrt(k)
# F=sum |J| - min |J| * (1-prod signs).
@lru_cache(None)
def score(a):
    v=0
    if all(i%2==0 for i in a):
        if sum(a)==a[-1]:v=integrate(lambda x:tail(a[-1],x))
        v-=integrate(lambda x:math.prod(tail(i,x) for i in a))
    elif all(i%2 for i in a):
        v+=integrate(lambda x:math.prod(tail(i,x) for i in a))
    return v
# B0=sign J0 except on argmin=0 when equal to the product of other signs.
@lru_cache(None)
def bond(k,other):
    if any(i%2==(k%2) for i in other):return 0.
    v=tail(k,0) if not sum(other) else 0.
    return v+(-1)**k*integrate(lambda x:dens(x)*P(k,x)*math.prod(tail(i,x) for i in other))
G=R=w=0.
for b in product(range(8),repeat=4):
    if sum(b)>7:continue
    a=(b[0]+1,*b[1:])
    v=bond(b[0],tuple(sorted(b[1:])))
    assert abs(v-math.sqrt(a[0])*score(tuple(sorted(a))))<1.e-10
    w+=v*v
    G+=v*v*math.exp(-.2*sum(b))
    R+=v*v*math.exp(-.2*sum(i>0 for i in b))
assert 0<G<R<w<1
print("Projection through degree 7: mass, Gaussian, resampling",*(f"{v:.7f}" for v in (w,G,R)))
