"""Exact certificate for PC-1541. Run with Python and NumPy, no input."""
from collections import Counter
from itertools import combinations, product
import numpy as np


def upward(n):
    # Section at last bit 0 must be contained in section at bit 1.
    if n == 0:
        return [0, 1]
    smaller = upward(n - 1)
    return [a | (b << (1 << (n-1))) for a in smaller for b in smaller
            if (a & b) == a]


def incomparable(n):
    return [(f, g) for f, g in combinations(upward(n), 2)
            if (f & g) not in (f, g)]


def diff(f, u, v):
    return ((f >> u) & 1) - ((f >> v) & 1)


def test(rows, pairs, masks):
    n = len(masks).bit_length() - 1
    pos = {m: i for i, m in enumerate(masks)}
    cols = [k for k, (u,v) in enumerate(pairs) if u in pos and v in pos]
    small = [(pos[pairs[k][0]],pos[pairs[k][1]]) for k in cols]
    events = incomparable(n)
    sign = np.array([[diff(f,u,v)*diff(g,u,v) for u,v in small]
                     for f,g in events], dtype=np.int64)
    unique = np.unique(rows[:, cols], axis=0)
    assert int(unique.max()) * len(cols) < 2**63
    ans = unique @ sign.T
    assert ans.min() >= 0
    return len(events), len(unique), int(ans.min())


def bernstein(triples):
    edges = [3,5,6,9,10,12] + triples
    # Group assignments by recorded set and monomial of normalized weight.
    count = Counter()
    for a in product(range(3), repeat=4):
        exps = tuple(len({a[i] for i in range(4) if (b >> i) & 1}) - 1
                     for b in edges)
        if 2 in exps:
            continue
        mask = sum(1 << i for i in range(4) if a[i] == 0)
        count[mask,exps] += 1
    grid = np.array(list(product(range(3), repeat=len(edges))), dtype=np.int64)
    pairs = list(combinations(range(16), 2))
    rows = np.zeros((len(grid),len(pairs)), dtype=np.int64)
    # Axes: edge type, exponent of parameter, Bernstein index.
    num = np.array([[[2,2,2],[0,1,2],[0,0,2]],
                    [[4,4,4],[0,1,2],[0,0,1]]], dtype=np.int64)
    cache = {}
    for (u,r),a in count.items():
        for (v,s),b in count.items():
            if u >= v:
                continue
            power = tuple(i+j for i,j in zip(r,s))
            if power not in cache:
                vec = np.ones(len(grid), dtype=np.int64)
                for j,d in enumerate(power):
                    vec *= num[int(j>=6), d, grid[:,j]]
                cache[power] = vec
            rows[:,pairs.index((u,v))] += a*b*cache[power]
    print('triples', triples, 'grid',len(grid),'max column entry',rows.max())
    print('free (event pairs, distinct rows, minimum)', test(rows,pairs,list(range(16))))
    pin_stats = []
    for i,b in product(range(4),range(2)):
        masks = [m for m in range(16) if (m>>i)&1 == b]
        pin_stats.append(test(rows,pairs,masks))
    print('one-bit pins',len(pin_stats),'event pairs each',pin_stats[0][0],
          'minimum',min(t[2] for t in pin_stats))


def witness():
    # Directly count all seven-vertex colorings, independently of the reduction.
    c = Counter()
    for a in product(range(3), repeat=7):
        if all(a[j] != a[i] for j,e in enumerate([3,5,14],4)
               for i in range(4) if (e>>i)&1):
            c[sum(1<<i for i in range(4) if a[i]==0)] += 1
    print('FKG violation weights', [c[m] for m in (1,8,9,0)])
    assert c[1]*c[8] > c[9]*c[0]


if __name__ == '__main__':
    print('up-sets on 4 and 3 coordinates',len(upward(4)),len(upward(3)))
    for triples in ([], [7], [7,11]):
        bernstein(triples)
    witness()
