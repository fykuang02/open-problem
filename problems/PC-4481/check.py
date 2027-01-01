"""Test the four-replica observable for a three-spin chain with a hidden spin."""
from itertools import product
from math import cosh,exp,log,log1p,pi,sqrt

pairs = list(product((-1,1),repeat=2))
events = 0
for seq in product(pairs,repeat=4):
    hit = all(sum(v)==0 for v in ([a for a,b in seq],[b for a,b in seq],[a*b for a,b in seq]))
    assert hit == (len(set(seq))==4)
    events += int(hit)
assert events==24

def g(x):
    return exp(-x*x/2)/sqrt(2*pi)

def coeff(w,T):
    # Exponent in physical units after summing the middle spin.
    def l(z):
        return abs(z)+(T*log1p(exp(-2*abs(z)/T)) if T else 0.)
    return tuple(sum(s*l(w+a+b) for (a,b),s in zip(pairs,sign))/4
                 for sign in ([a for a,b in pairs],[b for a,b in pairs],[a*b for a,b in pairs]))

def test(w,T):
    U,V,J=coeff(w,T)
    c=J/T
    # midpoint grid in scaled coordinates
    grid=[(i+.5)*.1 for i in range(-140,140)]
    mass=0.
    total=0.
    for x in grid:
        for y in grid:
            k=(2*exp(c)*cosh(x+y)+2*exp(-c)*cosh(x-y))**(-4)
            mass+=k
            total+=k*g(T*x-U)*g(T*y-V)
    for x,y in [(0,0),(2,-1),(-3,1)]:
        weights=[2*cosh((w+a+b)/T)*exp(a*(x-U/T)+b*(y-V/T)) for a,b in pairs]
        prob=1.
        for h in weights:
            prob*=h/sum(weights)
        assert abs(prob*(2*exp(c)*cosh(x+y)+2*exp(-c)*cosh(x-y))**4-1)<1e-10
    return mass*1.44,total*1.44

for w in (2.5,.5):
    U,V,J=coeff(w,0)
    target=g(-U)*g(-V) if J==0 else 0.
    print("middle field",w,"ground J",J,"target",round(target,8))
    for t in (.25,.125,.0625,.03125):
        mass,R=test(w,t)
        print(t,round(mass,10),round(R,10))
    assert abs(mass-(J==0))<1e-7
    assert abs(R-target)<1e-6
single=sum(.05*.5/cosh((i+.5)*.05)**2 for i in range(-400,400))
assert abs(single-1)<1e-12
print("balanced triples of sums",events,"one-site mass",round(single,10))
