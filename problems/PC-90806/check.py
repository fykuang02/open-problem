from collections import Counter
from functools import lru_cache


def match(d=None):
    if d is None:
        d = {}
    if len(d) == 8:
        yield tuple(d[x] for x in range(8))
        return
    x = next(x for x in range(8) if x not in d)
    for a in range(3):
        y = x ^ (1 << a)
        if y not in d:
            yield from match({**d, x: a, y: a})
        yield from match({**d, x: a + 3})


@lru_cache(None)
def canon(f):
    return min(
        tuple(
            (a // 3) * 3 + (1 - a % 3 if swap and a % 3 < 2 else a % 3)
            for i in range(4)
            for a in [f[((i >> 1) + 2 * (i % 2) if swap else i) ^ flip]]
        )
        for swap in range(2)
        for flip in range(4)
    )


def test(d):
    n = sum(a < 3 for a in d) // 2
    p = 0
    c = Counter()
    for a in range(3):
        b, h = (a + 1) % 3, (a + 2) % 3
        for s in range(2):
            f = tuple(
                (t // 3) * 3 + ((t % 3 - b) % 3)
                for i in range(4)
                for t in [d[(s << a) + ((i % 2) << b) + ((i // 2) << h)]]
            )
            p += len(set(f)) == 1 and f[0] < 2
            f = canon(f)
            g = canon(tuple(7 - t if t % 3 == 2 else t for t in f))
            c[f] += 1
            c[g] -= 1
    return 2 * (n - p), n - 4 * (p == 4), c


weights = {
    "0022": 6,
    "0024": 3,
    "2223": -3,
    "2225": -9,
    "2233": 6,
    "2234": -2,
    "2244": 6,
    "2245": 3,
    "2332": 6,
    "2333": 7,
    "2334": -1,
    "2342": 2,
    "2343": 3,
    "2433": 3,
}
w = {tuple(map(int, k)): v for k, v in weights.items()}
slacks = Counter()
for d in match():
    a, b, c = test(d)
    slack = 30 * a - 24 * b - sum(v * w.get(f, 0) for f, v in c.items())
    assert slack >= 0, (d, a, b, c, slack)
    slacks[slack] += 1
print("decorated cubes", sum(slacks.values()))
print("minimum slack", min(slacks), "number tight", slacks[0])
