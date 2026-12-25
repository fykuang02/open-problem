"""Finite-strip identities for two-sided deposition. Python 3.10+, standard library."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache

W = 5
ORIGIN = W // 2
SEED = tuple(0 if x == ORIGIN else -1 for x in range(W))  # -1 means absent

def dual(f, x):
    if f[x] == -1:
        return f
    g = list(f)
    g[x] = f[x] + 1
    for y in (x-1, x+1):
        if 0 <= y < W:
            g[y] = max(f[y], f[x])
    return tuple(g)

def flat(f, x):
    g = list(f)
    g[x] += 1
    for y in (x-1, x+1):
        if 0 <= y < W:
            g[x] = max(g[x], f[y])
    return tuple(g)

def histogram(initial, event, observable, steps):
    distribution = Counter({initial:1})
    for _ in range(steps):
        nxt = Counter()
        for f, count in distribution.items():
            for x in range(W):
                nxt[event(f, x)] += count
        distribution = nxt
    result = Counter()
    for f,count in distribution.items():
        result[observable(f)] += count
    assert sum(result.values()) == W**steps
    return dict(sorted(result.items()))

def test_threshold(n):
    @lru_cache(None)
    def compute(f):
        # E T, E T^2, E A^2, E B, expected accumulated centered drop square
        if max(f) >= n:
            return (Q(0),)*5
        rows = [compute(dual(f, x)) for x in range(W) if f[x] >= 0]
        rate = len(rows)
        wait = Q(1, rate)
        em, et2, ea2, eb, spread = [sum(col) / rate for col in zip(*rows)]
        mean = wait + em
        drops = [mean - r[0] for r in rows]
        assert min(drops) >= 0 and sum(drops) == 1
        spread += sum((d-wait)**2 for d in drops) / rate
        return (mean, et2 + 2*wait*em + 2*wait**2, ea2 + 2*wait*em + wait**2,
                eb + wait**2, spread)
    m, t2, a2, b, spread = compute(SEED)
    assert t2 == a2 + b
    assert a2 - m**2 == spread
    print(f"n={n}, states={compute.cache_info().currsize}")
    print(f"Var(T)={t2-m**2}, E(B)={b}, Var(A)=centered drop sum={spread}")

if __name__ == "__main__":
    steps = 8
    observed = histogram((0,)*W, flat, lambda f:f[ORIGIN], steps)
    reversed_law = histogram(SEED, dual, max, steps)
    assert observed == reversed_law
    print(f"strip width={W}, clock words={W**steps}, both histograms={observed}")
    for threshold in (2,3,4):
        test_threshold(threshold)
