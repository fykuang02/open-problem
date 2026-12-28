"""Nested coupling and scale checks for the one-way-bond argument."""
from itertools import product
from fractions import Fraction as Q
from random import Random
from collections import Counter, defaultdict

rng = Random(90834)


def nested(p, q, dim):
    pool, extra = p.copy(), q.copy()
    pairs = Counter()
    for j in range(dim + 1):
        left, right = defaultdict(list), defaultdict(list)
        for x in pool:
            if pool[x]:
                left[x[j:]].append(x)
            if extra[x]:
                right[x[j:]].append(x)
        for key in left:
            while left[key] and right[key]:
                a, b = left[key][-1], right[key][-1]
                amount = min(pool[a], extra[b])
                pool[a] -= amount
                extra[b] -= amount
                pairs[a, b] += amount
                if pool[a] == 0:
                    left[key].pop()
                if extra[b] == 0:
                    right[key].pop()
    assert sum(pool.values()) == sum(extra.values()) == 0
    for j in range(dim + 1):
        delta = Counter()
        for x in p:
            delta[x[j:]] += p[x] - q[x]
        assert sum(abs(v) for v in delta.values()) == 2 * sum(
            v for (a, b), v in pairs.items() if a[j:] != b[j:])
    return len(pairs)


total = 0
for dim in range(1, 10):
    for _ in range(30):
        p = {x: rng.randrange(9) for x in product((0, 1), repeat=dim)}
        values = list(p.values())
        rng.shuffle(values)
        total += nested(p, dict(zip(p, values)), dim)
print("joint nested TV checks:", 270, "coupled pairs:", total)
for d in (2, 3):
    # e < 3, e > 2. Geometric-ratio bound for the infinite tail.
    M = 20*d
    ratio = Q(2**d * 9, 2**M)
    near = Q(3**d * 9, 10000)
    far = Q(5**d * 81, 2**M) / (1 - ratio)
    assert near + far < Q(1, 4)
    assert 2*d*3 < 1000/8
    assert 2*d*3*3**3 < 1000
    k = d+1
    a = Q(2*d+1, 2*k)
    assert a < 1 and k*a > d
    assert k*a < k-Q(1, 4)
    print("d", d, "upper weight", near+far, "time exponent", a)
