"""Local algebra and deterministic moment inequalities, not aging data."""
from itertools import product
from math import exp, log
from random import Random
for T in (.55,.8,1.):
    h=[sum(x) for x in product((-1,1),repeat=6)]
    b=sum(abs(v)*(1-exp(-2*abs(v)/T)) for v in h)/64
    drift=sum(2*s*v*min(1,exp(-2*s*v/T)) for v in h for s in (-1,1))/128
    assert abs(drift+b) < 1.e-12
    delta=T*b**3/(336*288)
    print("T %.2f, initial drift %.10f, C1 lower %.7g"%(T,drift,(delta/3)**2))
rng=Random(9116)
for m in range(1,250):
    a=[rng.random() for _ in range(m)]
    I,J=[sum(r**j*v for r,v in enumerate(a,1)) for j in [1,2]]
    xi=J/I
    assert a[0]*xi <= J+1.e-12 and J <= 6*xi**3
print("249 moment tests passed")
