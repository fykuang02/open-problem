from itertools import product
from math import comb
from itertools import accumulate

for k in range(1,15):
    good = sum(min(accumulate(a))>=0 for a in product((-1,1),repeat=k))
    assert good == comb(k,k//2)
print('nonnegative sign strings at length', k, good)
# Units of 1/40, first/last intersection and five intermediate corners.
v = [(0,-60),(0,-40),(40,-40),(40,40),(-40,40),(-40,-60)]
count = 0
for d in product((-1,1),repeat=2*len(v)):
    p = [(x+d[2*i],y+d[2*i+1]) for i,(x,y) in enumerate(v)]
    w = 0
    for (x,y),(a,b) in zip(p,p[1:]+p[:1]):
        cross = x*b-y*a
        if y<0<b and cross>0:
            w += 1
        if b<0<y and cross<0:
            w -= 1
    assert w == 1
    count += 1
print('winding-one corner perturbations', count)
