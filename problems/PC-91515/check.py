from fractions import Fraction as F
from collections import Counter


def walks(n, path=((0, 0),)):
    if n == 0:
        yield path
        return
    x, y = path[-1]
    for z in ((x+1,y),(x-1,y),(x,y+1),(x,y-1)):
        if z not in path:
            yield from walks(n-1, path+(z,))


def unfold(a):
    b = [a[0]]
    lengths = []
    spans = []
    sign = 1
    while len(a)>1:
        j = max(range(len(a)), key=lambda i:(sign*a[i][0],i))
        assert j > 0
        lengths.append(j)
        spans.append(sign*(a[j][0]-a[0][0]))
        base = b[-1][0]
        b.extend((base+sign*(x-a[0][0]), y) for x,y in a[1:j+1])
        a = a[j:]
        sign *= -1
    assert all(u>v for u,v in zip(spans,spans[1:]))
    return b, tuple(lengths)


for n in (3, 7, 9):
    keys = set()
    height = Counter()
    for path in walks(n):
        i = min(range(n+1), key=lambda j:path[j][0])
        x,y = path[i]
        first,u = unfold(path[i::-1])
        second,v = unfold(((x-1,y),)+path[i:])
        c = tuple((x-a,b) for a,b in first[::-1])+tuple((a-x+1,b) for a,b in second[1:])
        assert len(set(c)) == n+2
        assert all(c[0][0]<=a<=c[-1][0] for a,b in c)
        key = (c,u,v)
        assert key not in keys
        keys.add(key)
        rows = [b for a,b in path]
        if min(rows)>=0:
            height[max(rows)] += 1
    z = F(2,3)
    exact = sum(a*z**h for h,a in height.items())
    cutoff = sum(z**h*sum(height[j] for j in range(h+1)) for h in range(n))
    assert exact == (1-z)*cutoff+z**n*sum(height.values())
    print(n, 'distinct encoded walks', len(keys), 'wall coefficients', [height[h] for h in range(n+1)])
