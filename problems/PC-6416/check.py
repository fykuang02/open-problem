"""Exact mask-kernel certificates. All arithmetic in this file is integral or rational."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product


def join_masks(mask, n):
    """Enumerate the possible second colours, component by component."""
    full = (1 << (n*n)) - 1
    black = sum(1 << i for i in range(n*n) if ((i//n)+(i%n)) % 2 == 0)
    left = sum(1 << (n*j) for j in range(n))
    right = left << (n-1)
    rem = mask ^ full
    parts = []
    while rem:
        old = 0
        part = rem & -rem
        while old != part:
            old = part
            sides = ((part & ~right) << 1) | ((part & right) >> (n-1))
            sides |= ((part & ~left) >> 1) | ((part & left) << (n-1))
            rows = (part << n) | (part >> n)
            rows |= (part << (n*n-n)) | (part >> (n*n-n))
            part |= rem & (rows | sides)
        parts.append(part)
        rem ^= part
    v = mask & black ^ black
    yield v
    # Binary reflected Gray code toggles the indicated connected component.
    for j in range(1, 2**len(parts)):
        v ^= parts[(j & -j).bit_length()-1]
        yield v


def orbit(x, n):
    full = (1 << (n*n)) - 1
    right = sum(1 << (n*j+n-1) for j in range(n))
    for k in range(4):
        for flip, v in enumerate([x, sum(((x >> (n*j)) & ((1 << n)-1)) << (n*(n-1-j)) for j in range(n))]):
            for dy in range(n):
                for dx in range(n):
                    if (k+flip+dy+dx)%2 == 0:
                        yield v
                    v = ((v & ~right) << 1) | ((v & right) >> (n-1))
                v = ((v << n) & full) | (v >> (n*n-n))
        x = sum(((x >> (n*j+i)) & 1) << (n*i+n-1-j) for i in range(n) for j in range(n))


def counts(n, q):
    def ok(a, b):
        return a != b if q == 3 else a*b == 0
    rows = [r for r in product(range(q), repeat=n)
            if all(ok(x, y) for x, y in zip(r, r[1:]+r[:1]))]
    edges = [[k for k, r in enumerate(rows) if all(ok(x,y) for x, y in zip(r, t))]
             for t in rows]
    value = 0
    for i in range(len(rows)):
        f = [int(i == j) for j in range(len(rows))]
        for _ in range(n):
            f = [sum(f[j] for j in ns) for ns in edges]
        value += f[i]
    return value


def graph(n, reduced):
    masks, sizes, ids, rows = [], [], {}, []

    def index(x):
        if x not in ids:
            images = set(orbit(x, n)) if reduced else {x}
            k = len(masks)
            for m in images:
                assert m not in ids
                ids[m] = k
            masks.append(x)
            sizes.append(len(images))
        return ids[x]

    index(0)
    for m in masks:
        rows.append(Counter(index(b) for b in join_masks(m, n)))
    assert sum(sizes) == counts(n, 2)
    degrees = [sum(r.values()) for r in rows]
    weights = [s*d for s, d in zip(sizes, degrees)]
    assert sum(weights) == counts(n, 3)
    for i, r in enumerate(rows):
        for j, k in r.items():
            assert k*sizes[i] == rows[j][i]*sizes[j]
    print(f"n={n}, masks={sum(sizes)}, colourings={sum(weights)}, matrix order={len(rows)}")
    return masks, rows, degrees, weights


def inertia(rows, d, q):
    # Count negative squares of qD-W, eliminating lowest degree vertices first.
    a = []
    for i, row in enumerate(rows):
        temp = {j: Q(-e) for j, e in row.items()}
        assert i not in temp
        temp[i] = d[i]*q
        a.append(temp)
    live = set(range(len(rows)))
    neg = 0
    width = 0
    while live:
        i = min(live, key=lambda i: (len(a[i]), i))
        live.remove(i)
        r = a[i]
        v = r.pop(i)
        assert v
        neg += (v < 0)
        width = max(width, len(r))
        for j in r:
            u = a[j].pop(i)/v
            for k in r:
                a[j][k] = a[j].get(k, 0) - u*r[k]
    return neg, width


def lower_bound(n, masks, rows, degrees, weights):
    # Power iteration on the exact spatial quotient, clearing denominators.
    black = sum(1 << i for i in range(n*n) if ((i//n)+(i%n)) % 2 == 0)
    f = [((x & black).bit_count() - (x & ~black).bit_count())**3 for x in masks]
    m = sum(weights)
    avg = sum(x*w for x, w in zip(f, weights))
    f = [m*x-avg for x in f]
    D = max(degrees)
    assert all(D % d == 0 for d in degrees)
    for step in range(61):
        g = [(D//d)*sum(f[j]*e for j, e in r.items()) for d, r in zip(degrees, rows)]
        if step in [0, 10, 30, 60]:
            assert sum(x*w for x, w in zip(f, weights)) == 0
            val = Q(sum(x*y*w for x, y, w in zip(f, g, weights)),
                    D*sum(x*x*w for x, w in zip(f, weights)))
            lower = 3/(2*(1-val))
            print(f"  steps={step}, floor(10^8 * t_rel lower bound)={int(lower*10**8)}")
        f = g
    return lower


for side in (2, 4):
    _, data, deg, _ = graph(side, False)
    l, u = {2: (749999999, 750000001), 4: (901542782, 901542783)}[side]
    for v, expected in ((l, 2), (u, 1)):
        count, width = inertia(data, deg, Q(v, 10**9))
        print(f"  q={v}/10^9, negative pivots={count}, width={width}")
        assert count == expected
    print(f"  t_rel lies in ({Q(3*10**9,2*(10**9-l))},{Q(3*10**9,2*(10**9-u))})")
    if side == 4:
        count, _ = inertia(data, deg, Q(801, 1000))
        assert count == 2
        print(f"  q=801/1000, negative pivots={count}")
for side in (4, 6):
    lower = lower_bound(side, *graph(side, True))
    assert lower > (Q(750000000, 49228609) if side == 4 else Q(1721348146, 10**8))
