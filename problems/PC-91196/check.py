"""Exact checks in a polynomial spin basis, with h = 2j and deficits r."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, prod


def add(*terms):
    out = defaultdict(Q)
    for scale, v in terms:
        for r, x in v.items():
            out[r] += scale * x
    return {r: x for r, x in out.items() if x}


def swap(v, a, b):
    w = {}
    for key, x in v.items():
        r = list(key)
        r[a], r[b] = r[b], r[a]
        w[tuple(r)] = x
    return w


def ladder(h, v, up):
    w = defaultdict(Q)
    for r, x in v.items():
        for a, n in enumerate(r):
            f = n if up else h - n
            if f:
                key = list(r)
                key[a] += -1 if up else 1
                w[tuple(key)] += f * x
    return add((1, w))


@lru_cache(None)
def pair(h, i, n):
    if n == 0:
        d = h - i
        return {(k, d - k): (-1)**k * comb(d, k) for k in range(d + 1)}
    return add((Q(1, 2*i - n + 1), ladder(h, pair(h, i, n-1), False)))


def coupled(h, i, total):
    t = 2*i - total
    w = defaultdict(Q)
    for k in range(t + 1):
        for r, x in pair(h, i, k).items():
            for s, y in pair(h, i, t-k).items():
                w[r+s] += (-1)**k * comb(t, k) * x * y
    return add((1, w))


def norm2(h, v):
    return sum(Q(x*x, prod(comb(h, n) for n in r)) for r, x in v.items())


def casimir(h, v, a, b):
    w = defaultdict(Q)
    for r, x in v.items():
        w[r] += Q(h*(h+2) + (h-2*r[a])*(h-2*r[b]), 2) * x
        for i, k in ((a, b), (b, a)):
            f = r[i] * (h-r[k])
            if f:
                key = list(r)
                key[i] -= 1
                key[k] += 1
                w[tuple(key)] += f * x
    return add((1, w))


def diff(h, v):
    return add((1, casimir(h, v, 0, 1)), (-1, casimir(h, v, 2, 3)))


def gram(v):
    w = swap(v, 1, 2)
    return add((1, v), (-1, w), (1, swap(w, 0, 1)))


def beta2(h, i, total, ell):
    return Q(((h+1)**2-ell**2) * ((total+i+1)**2-ell**2)
             * (ell**2-(total-i)**2), 4*(4*ell**2-1))


def check(h, i, total):
    v = coupled(h, i, total)
    assert v and not ladder(h, v, True)
    assert not diff(h, v)
    assert casimir(h, v, 0, 1) == add((i*(i+1), v))
    k = gram(v)
    for a in range(3):
        assert not add((1, k), (1, swap(k, a, a+1)))
    assert gram(k) == add((3, k))
    w = swap(v, 1, 2)
    dw = diff(h, w)
    assert norm2(h, dw) == 2*norm2(h, v)*sum(
        beta2(h, i, total, p) for p in (i, i+1))
    d2w = diff(h, dw)
    d2k = diff(h, diff(h, k))
    assert d2k == add((-1, d2w), (1, swap(d2w, 0, 1)))
    m2, m4 = norm2(h, diff(h, k)), norm2(h, d2k)
    assert m2*m2 <= norm2(h, k)*m4
    if not total:
        assert m4 == 0
    return m2*m2 / (norm2(h, v)*m4) if m4 else None


if __name__ == "__main__":
    for h in (7, 11, 15):
        i = 4
        results = [check(h, i, total) for total in range(0, 2*i+1, 2)]
        print(f"2j={h}, i={i}: exact identities passed for I=0,2,4,6,8")
        print("  positive-I moment lower bounds (rounded, '-' if fourth moment zero):",
              " ".join("-" if r is None else f"{float(r):.6f}" for r in results[1:]))
