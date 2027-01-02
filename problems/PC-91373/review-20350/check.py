"""Check replay with opposite legal orders on saturated and perturbed cubes."""
from itertools import product
from collections import deque

sites = list(product(range(-4,5), repeat=3))
o = (0,0,0)
norm = lambda x: max(map(abs,x))
nb = {x:[tuple(v+d*(i==j) for j,v in enumerate(x))
         for i in range(3) for d in (-1,1)] for x in sites}
tested = 0
for cut in range(7):
    a = {x: 5-int(norm(x)==4 and sum(x)%7 < cut) for x in sites}
    a[o] += 1
    waves = []
    while a[o] >= 6:
        q = deque([o])
        w = set()
        while q:
            x = q.pop() if len(waves)%2 else q.popleft()
            assert x not in w and a[x]>=6
            w.add(x)
            a[x] -= 6
            for y in nb[x]:
                if y in a:
                    a[y] += 1
                    if y!=o and a[y]==6:
                        q.append(y)
        waves.append(w)
    for i,w in enumerate(waves):
        for s in range(1,5):
            if all(x in w for x in sites if norm(x)<=s):
                assert i+1<len(waves) and max(map(norm,waves[i+1]))>=s-1
                tested += 1
print(tested, 'replay implications verified')
assert tested > 0
