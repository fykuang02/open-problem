from fractions import Fraction as F
import math, cmath, random
for i in range(1,101):
    eta=F(i,100)
    r=-F(3,2)+eta
    t=-F(11,2)+4*eta
    assert 3*r-1-t==-eta and -2*r>=eta
print("100 rational choices of eta verified")
random.seed(90789)
n=4096
roots=[cmath.exp(1j*math.pi*i/3) for i in range(6)]
freq=list(range(1,9))+list(range(-8,0))
assert 2*math.pi*8/n*math.sqrt(len(freq))<=0.25
basis={k:[cmath.exp(-2j*math.pi*k*x/n) for x in range(n)] for k in freq}
def check(v):
    variance=1-abs(sum(v)/n)**2
    c={k:sum(a*b for a,b in zip(v,basis[k]))/n for k in freq}
    err=variance-sum(abs(a)**2 for a in c.values())
    assert variance<=256*len(freq)*err+1e-10
    for t in (1,23,97,511,n//2):
        d=sum(abs(c[k]*(basis[k][t]-1))**2 for k in freq)
        if len(freq)*d<=0.25:
            assert sum(abs(v[(x+t)%n]-v[x])**2 for x in range(n))/n<=16*err+1e-9
    return err
e=check([1]*(n//2)+[-1]*(n//2))
exact=1-sum((2/(n*math.sin(math.pi*k/n)))**2 for k in freq if k%2)
assert abs(e-exact)<1e-10
print("half-cycle residual rounded",round(e,8))
check([1]*n)
for _ in range(20):
    check([random.choice(roots) for _ in range(n)])
print("constant, step and 20 seeded six-valued words verified")
