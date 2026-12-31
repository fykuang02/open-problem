from itertools import product
from math import log2, sqrt

for a in range(1,16):
    for x in range(60):
        assert sum(a<=i<=x for i in range(1,60)) == max(0,x-a+1)

def deficit(p):
    return 1+sum(q*log2(q) for q in (p,1-p) if q)

count=0
for length in range(1,8):
    for path in product([0,.25,.5,.75,1], repeat=length-1):
        mass=1
        linear=cost=weights=0
        for j,u in enumerate(path+(0,)):
            w=2**(-(length-1-j)/2)
            linear+=w*(sqrt(mass/2)-sqrt(mass*u))
            weights+=w
            cost+=w*mass*deficit(u)
            mass*=u
        assert abs(linear-2**(-length/2))<1e-12
        assert 2**(-length)<=weights*cost+1e-12
        assert weights<3.42
        count+=1
print("Excess charge pairs",15*60)
print("Empty-descendant paths",count)
print("Oscillation allowance fraction",round(2*(3+1/(sqrt(2)-1))/64,8))
