"""Finite parity, winding and dyadic deviation checks."""
from random import Random

rng = Random(91516)
directions = [tuple(sign * int(i == j) for i in range(3))
              for j in range(3) for sign in (-1, 1)]


def energy(path):
    T = len(path) - 1
    h = 1 << (T - 1).bit_length()
    g = path + [path[-1]] * (h - T)
    e = sum(x*x for x in g[h])/h
    d = 0.
    while h > 1:
        for i in range(0, len(g)-1, h):
            a, b, m = g[i], g[i+h], g[i+h//2]
            e += sum((2*z-x-y)**2 for x,y,z in zip(a,b,m))/h
            d += max(sum((z-x-(y-x)*j/h)**2 for x,y,z in zip(a,b,g[i+j]))
                     for j in range(h+1))/h
        h //= 2
    assert e == T
    assert d <= (1 - 2**(-.5))**(-2) * T
    return d/T


for n in (3, 5, 7):
    from itertools import product
    p = {}
    for v in product(range(n), repeat=3):
        a = list(range(6))
        rng.shuffle(a)
        for i in range(6):
            p[v, a[i]] = a[i ^ 1]
    winding = []
    ratios = []
    while p:
        start = v, i = next(iter(p))
        path = [(0, 0, 0)]
        while True:
            j = p.pop((v,i))
            assert p.pop((v,j)) == i
            path.append(tuple(x+y for x,y in zip(path[-1],directions[j])))
            v = tuple((x+y)%n for x,y in zip(v,directions[j]))
            i = j ^ 1
            if (v,i) == start:
                break
        assert all(x%n == 0 for x in path[-1])
        winding.append(tuple(x//n for x in path[-1]))
        ratios.append(energy(path))
    assert all(sum(w)%2 == 1 for w in zip(*winding))
    print(n, 'circuits', len(winding), 'winding', sum(any(w) for w in winding),
          'max deviation energy/length', round(max(ratios), 6))
