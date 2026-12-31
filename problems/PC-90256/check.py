from fractions import Fraction as F
from random import Random
rng = Random(90256)
for m in range(8, 125):
    x = [F(0)] + sorted(F(rng.randrange(10000),10000) for _ in range(m)) + [F(1)]
    d = max(b-a for a,b in zip(x,x[1:]))
    for r in range(1,1+int(1/(4*d))):
        for j in range(2*r):
            g = [max(0,1-abs(4*r*u-(2*j+1))) for u in x]
            assert sum(t*t for t in g) >= 1/(32*r*d)
assert 512*7//4 == 896
print('Spacing-dependent norm bounds verified on 117 rational meshes.')
