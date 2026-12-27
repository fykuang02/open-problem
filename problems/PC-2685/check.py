"""Reproduce the finite-chain ground-state certificates using only integers.
Fractions are used for bounds. Float conversions only format final results.
"""
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import factorial, lcm


def matrix(n, m, w):
    """Sparse row dictionaries for the integer matrix K = -scale * H/J."""
    scale = lcm(w.denominator, *(d**3 for d in range(1, n)))
    words = list(product(range(m), repeat=n))
    idx = {x: i for i, x in enumerate(words)}
    rows = []
    for x in words:
        row = {}
        for i in range(n):
            for sign in (-1, 1):
                y = list(x)
                y[i] += sign
                if 0 <= y[i] < m:
                    row[idx[tuple(y)]] = scale*w.numerator//w.denominator
        for i, j in combinations(range(n), 2):
            if abs(x[i]-x[j]) == 1:
                y = list(x)
                y[i], y[j] = y[j], y[i]
                row[idx[tuple(y)]] = scale//(j-i)**3
        rows.append(row)
    assert all(rows[j][i] == c for i, row in enumerate(rows) for j, c in row.items())
    return scale, words, idx, rows


def collatz(rows):
    shift = max(sum(row.values()) for row in rows)
    scale = 10**36
    v = [scale]*len(rows)
    for step in range(1, 40001):
        a = [sum(c*v[j] for j, c in row.items()) for row in rows]
        if step % 100 == 0:
            quotients = [Q(t, x) for t, x in zip(a, v)]
            lo, hi = min(quotients), max(quotients)
            if hi-lo < Q(1, 10**23):
                return lo, hi, v, step
        y = [t + shift*x for t, x in zip(a, v)]
        peak = max(y)
        v = [max(1, s*scale//peak) for s in y]
    raise ArithmeticError("increase the iteration cap")


def blocks(words, idx, rows, m, z):
    """Integer representations of q(zI-K) by congruence on orbit bases."""
    for sr, ss in product([1, -1], repeat=2):
        owner = {}
        seen = set()
        dim = 0
        for a, x in enumerate(words):
            if a in seen:
                continue
            y = tuple(m-1-t for t in x)
            orbit = [(x, 1), (x[::-1], sr), (y, ss), (y[::-1], sr*ss)]
            seen.update(idx[t] for t, sign in orbit)
            if any(t == x and sign == -1 for t, sign in orbit):
                continue
            for t, sign in orbit:
                i = idx[t]
                assert owner.get(i, (dim, sign)) == (dim, sign)
                owner[i] = dim, sign
            dim += 1
        block = [[0]*dim for _ in range(dim)]
        for i, (a, ca) in owner.items():
            block[a][a] += z.numerator
            for j, value in rows[i].items():
                if j in owner:
                    b, cb = owner[j]
                    block[a][b] -= ca*cb*z.denominator*value
        assert all(block[i][j] == block[j][i] for i in range(dim) for j in range(i))
        yield block


def inertia(a):
    """Upper-triangular Bareiss elimination. Pivots are leading minors."""
    prev, negative = 1, 0
    n = len(a)
    for k in range(n):
        r = a[k]
        pivot = r[k]
        assert pivot
        negative += (prev < 0) != (pivot < 0)
        for i in range(k+1, n):
            row, t = a[i], r[i]
            for j in range(i, n):
                row[j] = (pivot*row[j]-t*r[j])//prev
        prev = pivot
    return negative


def purity(words, v, den):
    """Largest trial reduced-state purity, considering each split once."""
    n = len(words[0])
    maximum = Q(0)
    for size in range(1, n//2+1):
        for cut in combinations(range(n), size):
            if size*2 == n and 0 not in cut:
                continue
            rows = {}
            # Cartesian product enumeration preserves the complement order.
            for x, amplitude in zip(words, v):
                rows.setdefault(tuple(x[i] for i in cut), []).append(amplitude)
            s = sum(sum(u*t for u, t in zip(a, b))**2
                    for a in rows.values() for b in rows.values())
            maximum = max(maximum, Q(s, den**2))
    return maximum


def width_test():
    """Four distinct levels. Add the sole incompatible pair of tags."""
    labels = list(permutations(range(1, 5)))
    index = {x: i for i, x in enumerate(labels)}
    radii = []
    for allow14 in (False, True):
        rows = []
        for x in labels:
            row = {}
            for i, j in combinations(range(4), 2):
                if abs(x[i]-x[j]) in ((1, 3) if allow14 else (1,)):
                    y = list(x)
                    y[i], y[j] = y[j], y[i]
                    row[index[tuple(y)]] = 216//(j-i)**3
            rows.append(row)
        lo, hi, _, _ = collatz(rows)
        radii.append((lo/216, hi/216))
    gain = radii[1][0]-radii[0][1]
    small, rowmax = Q(1, 27), Q(17, 8)
    assert gain > 0 and gain**2 + 2*rowmax*gain > small**2
    print(f"Four distinct levels, adding (1,4): gain/J >= {gain*10**9//1/10**9:.9f} (rounded down)")


def display(n, w, difference):
    m = 5
    scale, words, idx, rows = matrix(n, m, w)
    lo, hi, v, steps = collatz(rows)
    z = Q(2*int(lo)-difference, 2)
    assert z < lo
    print(f"N={n} M={m} w/J={w} scale={scale} steps={steps}", flush=True)
    data = [(len(a), inertia(a)) for a in blocks(words, idx, rows, m, z)]
    print("  (dimension,negative pivots) ++,+-,-+,--", data, flush=True)
    gap = (lo-z)/scale
    print(f"  z/scale={z/scale} Perron/scale={float(lo/scale):.12f} gap/J lower bound (rounded)={float(gap):.10f}")
    assert sum(d for d, _ in data) == len(words)
    assert sum(c for _, c in data) == 1
    infidelity = (hi-lo)/(lo-z)
    assert infidelity < Q(1, 10**20)
    print("  trial infidelity < 1e-20")
    p = [x*x for x in v]
    den = sum(p)
    reduced = purity(words, v, den)
    bound = next(Q(i, 1000) for i in range(1001) if Q(i, 1000)**2 >= reduced)
    bound += Q(1, 10**10)
    threshold = -hi/scale + gap*(1-bound)
    print(f"  max purity={float(reduced):.9f} biseparable overlap<={float(bound):.10f}")
    print(f"  biseparable energy/J >= {threshold*1000000//1/1000000:.6f} (rounded down)")
    if n == 4 and w == Q(1, 6):
        assert (Q(-302, 100)+hi/scale)/gap < Q(22, 1000)
        assert gap > Q(7, 100)
        assert sum(Q(10**k, factorial(k)) for k in range(30)) > 22000
        thermal = Q(624*7, 100*22000)
        assert -lo/scale+thermal < Q(-3015227, 10**6)
        print("  at k_B T/J <= 0.007, Gibbs energy excess/J < 0.002")
    wide = Q(sum(t for x, t in zip(words, p) if max(x)-min(x) >= 3), den)
    print(f"  P(width>=4)={float(wide):.9f}")
    print("  distance P0 P1 P2 P3 P4 mean_square")
    for d in range(1, n):
        hist = [0]*m
        for x, t in zip(words, p):
            for i in range(n-d):
                hist[abs(x[i]-x[i+d])] += t
        assert sum(hist) == den*(n-d)
        probs = [Q(t, sum(hist)) for t in hist]
        moment = sum(i*i*t for i, t in enumerate(probs))
        print(" ", d, *(f"{float(x):.9f}" for x in [*probs, moment]))


if __name__ == "__main__":
    width_test()
    display(3, Q(1, 6), 2)
    display(4, Q(1, 6), 29)
    display(4, Q(1, 3), 73)
