"""Exact sector transfer for a simple cubic comparison graph.
Run with Python 3.10+.  Uses Python integers inside NumPy object arrays.
"""

import numpy as np
from itertools import product
from functools import lru_cache
from fractions import Fraction as F
import json, time

# Bits 0..3 of a column are at axial coordinates -1,0,1,2.
# Mark word interpreted as left + 2*right (0=off path, 1=on path).
M = range(4)
X = range(16)
ALL = list(product(M, repeat=5))
NUM, DEN = 213432, 1000000
GRID = 10**12
PANELS = 48


def need(ok, what):
    if not ok:
        raise ArithmeticError(what)


def canon(h):
    # rotations only: each sector is handed
    def rotated(g):
        return [(g[0],) + g[i:] + g[1:i] for i in range(1, 5)]

    return min(rotated(h) + rotated(tuple((0, 2, 1, 3)[m] for m in h)))


def mirror(h):
    return h[:1] + h[:0:-1]


REP = {h: canon(h) for h in ALL}
REPS = sorted(set(REP.values()))


def multiply(a, b):
    bt = list(zip(*b))
    return [[sum(i * j for i, j in zip(row, col)) for col in bt] for row in a]


def point(a, b):
    return [[x * y for x, y in zip(r, s)] for r, s in zip(a, b)]


def transfer(k, n):
    # Inputs are HT weights k*v/n and v, with v = NUM/DEN.
    d, low, high = DEN * n, NUM * k, NUM * n

    def sign(x, i):
        return 1 - 2 * ((x >> i) & 1)

    def weight(x, i, j, a):
        return d + (low if a >> i & a >> j & 1 else high) * sign(x, i) * sign(x, j)

    def axial(a):
        return [weight(x, 0, 1, a) * weight(x, 1, 2, a) * weight(x, 2, 3, a) for x in X]

    def radial(a):
        f = []
        for z in X:
            s = 1
            for i in range(4):
                s *= d + (low if a >> i & 1 else high) * sign(z, i)
            f.append(s)
        return [[f[x ^ y] for y in X] for x in X]

    spoke = {a: 9 + 2 * a for a in M}
    hub = {h: 6 + (h & 1) + 4 * (h & 2) for h in M}
    # K[m] has m as the bitwise intersection of both marks.
    K = [radial(a) for a in X]
    V = [axial(a) for a in X]

    def dress(mat, v):
        return [[x * y for x, y in zip(row, v)] for row in mat]

    # Per sector (rays a,b cyclically): y=a+b, p=2a, q=2a+b,
    # r=2a+2b, l=a+2b. Extra bonds p--q make the sector handed.
    # C(q,y) sums paths q--r--l--y, multiplies q--y, includes V(y).
    B = dress(K[15], V[15])
    # Add exterior paths p--3a--(3a+b)--q, r--(2a+3b)--(a+3b)--l.
    # The first link of the second path has its own length-three bypass
    # r--(3a+2b)--(3a+3b)--(2a+3b). B includes V at the target only.
    outside = point(B, multiply(multiply(B, B), K[15]))
    r_to_l = point(B, multiply(multiply(outside, B), K[15]))
    C = point(B, multiply(multiply(B, r_to_l), K[15]))
    PC = multiply(outside, C)
    sector = {}
    for a in M:
        mat = K[spoke[a]]
        # Include ray--p--q--y and ray--y, excluding V(ray).
        sector[a] = point(mat, multiply(dress(mat, V[15]), PC))
    bridge = {(a, b): multiply(sector[a], K[spoke[b]]) for a in M for b in M}

    # Compress each positive bridge and each positive unary once.
    # Lower grid integers have at least 60 bits, so multiplying by
    # 1+2^-60 per factor suffices for an upper enclosure.
    def shrink(x, den):
        f = (x << 80) // den
        need(f >= 2**60, "relative roundoff")
        return f

    bd = (2**44) * d**101
    bridge = {
        key: np.array([[shrink(x, bd) for x in row] for row in m], dtype=object)
        for key, m in bridge.items()
    }

    # Add a 5-site star at axial coordinates -2 and 3. Keep both
    # outer centers. Its four rays sum out to factors (1+s^2 h*r).
    @lru_cache(None)
    def unary(z, o, a):
        m = hub[o] & spoke[a]
        values = []
        for x in X:
            w = K[m][z & 15][x] * V[spoke[a]][x]
            for i, j in [(0, 4), (3, 5)]:
                w *= d * d + low * low * sign(x, i) * sign(z, j)
            values.append(shrink(w, d**11))
        return np.array(values, dtype=object)

    @lru_cache(None)
    def arc(z, o, a, b, c):
        return (bridge[a, b] * unary(z, o, b)) @ bridge[b, c]

    def spin_sum(h, right):
        o, a, b, c, e = h
        result = 0
        for z in range(64):
            if (z & 6) != 4 * right:
                continue
            u, v = unary(z, o, a), unary(z, o, c)
            left = arc(z, o, a, b, c)
            back = arc(z, o, c, e, a)
            acc = u @ (left * back.T) @ v
            m = hub[o] | 48
            result += (
                acc
                * weight(z, 0, 1, m)
                * weight(z, 2, 3, m)
                * weight(z, 0, 4, m)
                * weight(z, 3, 5, m)
            )
        return result

    out = {}
    for h in REPS:
        plus, minus = spin_sum(h, 0), spin_sum(h, 1)
        need(minus > 0 and plus > 0, "spin sums")

        # Same implicit positive scale at every k. Widen outwards.
        def up(x):
            return x + ((x * 9 + 2**60 - 1) >> 60)

        out[h] = (up(plus) + up(minus), up(plus) - minus, max(0, plus - up(minus)))
    arc.cache_clear()
    unary.cache_clear()
    return out


def tabulate(panels=PANELS, verbose=True):
    n = 6 * panels
    D = DEN * n
    total = {h: 0 for h in REPS}
    start = time.monotonic()
    from concurrent.futures import ProcessPoolExecutor

    pool = ProcessPoolExecutor(max_workers=3)
    tasks = {j: pool.submit(transfer, j, n) for j in range(n + 1) if j % 6 in [0, 1, 3, 5]}
    left = tasks[0].result()
    need(left[(3,) * 5][2] == 0, "all marked at zero")
    for i in range(panels):
        lo, mid, hi, right = (tasks[i * 6 + j].result() for j in [1, 3, 5, 6])
        for h in REPS:
            z = 3 * lo[h][2] + 2 * mid[h][2] + 3 * hi[h][2]

            def poly(data, j):
                e, numer, _ = data[h]
                return numer * (D * e + NUM * (6 * i + j) * numer)

            q = poly(left, 0) + 4 * poly(mid, 3) + poly(right, 6)
            need(q > 0, "Cauchy denominator")
            total[h] += GRID * NUM * 6 * D * z * z // (DEN * panels * 64 * q)
        if verbose:
            print("panel", i + 1, "/", panels, round(time.monotonic() - start, 2), "s", flush=True)
        left = right
    pool.shutdown()
    need(len(set(left.values())) == 1, "equal weights at right end")
    return {h: max(total[REP[h]], total[REP[mirror(h)]]) for h in ALL}


if __name__ == "__main__":
    print("orbits", len(REPS), flush=True)
    table = tabulate()
    print("min/max", min(table.values()), max(table.values()))
    with open("costs.json", "w", encoding="utf8") as f:
        json.dump([table[h] for h in ALL], f)
