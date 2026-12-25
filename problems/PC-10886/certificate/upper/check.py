"""Exact upper endpoint. Run with Python 3.10+ and NumPy, without -O."""

from fractions import Fraction as F
from itertools import product, permutations
from math import prod, ceil, floor
import numpy as np

from rows import make, S

POINT = F(79107, 50000)
X = F(176488, 10**6)
RHO_A, RHO_F = F(3069791, 2**24), F(9026880, 2**24)
ODDS = F(78, 1000)


def adj(x, y):
    return sum(abs(i - j) for i, j in zip(x, y)) == 1


def geometry():
    shell = [x for x in product(range(-2, 3), repeat=3) if sum(map(abs, x)) == 2]
    assert shell == S[7:]
    axial = [i for i, x in enumerate(shell) if 2 in map(abs, x)]
    corner = list(product((-1, 1), repeat=3))

    def orbit(x):
        return sorted(
            {tuple(i * j for i, j in zip(p, q)) for p in permutations(x) for q in corner}
        )

    center = orbit((1, 0, 0))
    assert center == S[1:7]
    groups = []
    for t in orbit((2, 1, 0)):
        a = next(x for x in orbit((3, 1, 0)) if adj(t, x))
        l = next(x for x in orbit((4, 1, 0)) if adj(a, x))
        m = next(x for x in orbit((3, 2, 0)) if adj(a, x))
        groups.append((t, a, l, m))
    links = [tuple(i for i, x in enumerate(shell) if adj(t, x)) for t, *_ in groups]
    assert len(set(links)) == 24 and all(len(e) == 2 for e in links)
    assert all(sum(i in axial for i in e) == 1 for e in links)
    assert all(sum(i in e for e in links) == (4 if i in axial else 2) for i in range(18))
    outside = corner + sum(map(list, groups), [])
    assert len(set(outside)) == 104
    for i, x in enumerate(outside):
        for j, y in enumerate(outside[:i]):
            assert adj(x, y) == (j >= 8 and i // 4 == j // 4 and 1 in {i % 4, j % 4})
        ns = [z for z in shell if adj(x, z)]
        assert len(ns) == (3 if i < 8 else 2 if i % 4 == 0 else 0)
    assert all(sum(adj(x, z) for z in outside) == 4 for i, x in enumerate(shell))
    # The six axial spins at radius 3 are conditioned, giving one extra bond each.
    assert all(
        sum(adj(x, z) for z in outside + center) == (5 if i in axial else 6)
        for i, x in enumerate(shell)
    )
    s = 1 / POINT
    T = lambda p: (p + s) / (1 + s * p)
    assert 0 < X < s**3 * T(s**3 * T(s**5) ** 2)
    h = (s * s + X) / (1 + s * s * X)
    assert 0 < RHO_A < s * h * h and 0 < RHO_F < h
    return shell, axial, corner, center, links


def odds_bound():
    # The corner is at the origin in these coordinates and old sign is + (bit 0).
    s = 1 / POINT
    sites = [x for x in product(range(-2, 3), repeat=3) if sum(map(abs, x)) <= 2]
    middle = (0, 0, 0)
    arms = [x for x in sites if adj(middle, x)]
    shell = sorted(set(sites) - set(arms) - {middle})
    outer = [x for x in arms if sum(x) > 0]
    others = [x for x in product((-2, 0), repeat=3) if x != middle]
    banned = [
        tuple(v + (1 + x[i]) * (i == k) for k, v in enumerate(x))
        for x in others
        for i in range(3)
    ]
    assert set(sites).isdisjoint(banned)
    assert len(arms) == 6 and len(shell) == 18 and len(outer) == 3
    # Three other corners at distance two have their three outward bonds replaced
    # by their source fields. Their worst fields are exactly three fixed plus spins.
    for x in set(shell) & set(others):
        assert all(y not in sites for y in banned if adj(x, y))
    # Sum shell spins at fixed seven inner spins in the all-plus boundary law.
    num, den = 0, 0
    for word in product((0, 1), repeat=7):
        v = word[0]
        mis = sum(bit != v for x, bit in zip(arms, word[1:]) if x not in outer)
        m = sum(bit for x, bit in zip(arms, word[1:]) if x in outer)
        w = s**mis
        for y in shell:
            n = sum(bit for x, bit in zip(arms, word[1:]) if adj(x, y))
            w *= s**n + s ** (6 - n)
        den += w * (s**m - s ** (6 - m)) * s ** (3 * v)
        num += w * (s ** (3 - m) - s ** (3 + m)) * s ** (3 * (1 - v))
    assert num > ODDS * den > 0
    print("floor(1e9 source odds lower bound) =", floor(10**9 * num / den))


def shell_arrays(shell, axial, corner, center, links, owner):
    s = 1 / POINT
    # Explicit Z_I at one word per orbit.
    # Recompute the other weights by the local fields as a histogram.
    words = np.arange(2**18, dtype=np.int64)
    pop = np.array([i.bit_count() for i in range(2**18)], dtype=np.int64)
    mask = lambda x: sum(1 << i for i, t in enumerate(shell) if adj(x, t))
    nn = np.array([pop[words & mask(x)] for x in center])
    d = sum(((words >> i) ^ (words >> j)) & 1 for i, j in links)
    assert (d % 2 == 0).all()
    d //= 2
    # Use one representative per owner after checking all words' energy histograms.
    code = np.minimum(sum(7**nn), sum(7 ** (5 - nn)))
    first = np.unique(owner, return_index=True)[1]
    for col in (d, code):
        assert np.array_equal(col[first][owner], col)
    xi2 = (s + s * X) ** 2 / ((1 + s * s * X) * (s * s + X))
    factors = [s**j + s ** (6 - j) for j in range(7)]

    def w0(i):
        z = sum(prod(factors[v + j] for j in nn[:, i]) for v in range(2))
        return z * xi2 ** int(d[i])

    weights = [w0(i) for i in first]
    mx = max(weights)
    assert min(weights) > 0
    return [a / mx for a in weights], np.array([pop[words & mask(x)] for x in corner])


def caps_and_shifts(corner, shifts):
    # Classes under 48 signed coordinate permutations and global spin flip.
    indices = [
        [corner.index(tuple(x[i] * t for i, t in zip(p, q))) for x in corner]
        for p in permutations(range(3))
        for q in corner
    ]
    rep = []
    for n in range(256):
        orbit = [sum(((n >> i) & 1) << j for j, i in enumerate(ix)) for ix in indices]
        rep.append(min(min(v, 255 - v) for v in orbit))
    cs = sorted(set(rep))
    assert cs == [0, 1, 3, 6, 7, 15, 22, 23, 24, 25, 27, 30, 60, 105]
    shiftsum = {c: F(0) for c in cs}
    for a, b, w in shifts:
        assert w > 0 and any(rep[a ^ (1 << i)] == b for i in range(8))
        shiftsum[a] -= ODDS * F(w, 10**9 * rep.count(a))
        shiftsum[b] += F(w, 10**9 * rep.count(b))
    # Integral multipliers w use a common denominator 10^9.
    # To prove the shifted upper bound it suffices to prove these exact caps.
    return {c: -F(2, 10**7) - shiftsum[c] for c in cs}


def field_bounds(owner, rs, shifts):
    shell, axial, corner, center, links = geometry()
    assert (
        owner.shape == (2**18,)
        and len(rs) == 3236
        and 0 <= int(owner.min()) <= int(owner.max()) < len(rs)
    )
    weights, counts = shell_arrays(shell, axial, corner, center, links, owner)
    probs = [RHO_A if i in axial else RHO_F for i in range(18)]
    s = 1 / POINT
    # Bound signed numerators of the cap tests by rounding upwards throughout.
    scale = 2**40
    factors = [(s**j + s ** (6 - j)) * POINT.numerator**6 for j in range(4)]
    assert all(0 < a <= factors[0] and a.denominator == 1 for a in factors)
    f = list(map(int, factors))
    denom = f[0] ** 8
    tab = np.zeros(9**3, dtype=object)
    for a, b, c in product(range(9), repeat=3):
        if a + b + c <= 8:
            tab[a + 9 * b + 81 * c] = f[0] ** (8 - a - b - c) * f[1] ** a * f[2] ** b * f[3] ** c
    caps = caps_and_shifts(corner, shifts)
    total = 0
    for c, cap in caps.items():
        base = np.array([ceil((r - cap) * w * scale) for r, w in zip(rs, weights)], dtype=object)[
            owner
        ]
        # Since 0 < tab[code] <= denom, the upward-rounded quotient fits int64.
        assert max(map(abs, rs)) + abs(cap) < 1
        code = sum(
            np.array([0, 1, 9, 81])[3 - row if (c >> j) & 1 else row]
            for j, row in enumerate(counts)
        )
        assert tab[code].min() > 0 and tab[code].max() <= denom
        raw = -((-base * tab[code]) // denom)
        assert -scale <= raw.min() <= raw.max() <= scale
        arr = raw.astype(np.int64)
        for i, rho in enumerate(probs):
            p, q = rho.numerator, rho.denominator
            # Prove signed-int64 safety before multiply, negate, divide and add.
            M = max(-int(arr.min()), int(arr.max()))
            assert max(p * M, 2 * M + 1) < 2**63
            v = arr.reshape(-1, 2, 2**i)
            v -= (-p * v[:, ::-1, :]) // q
        print(
            f"class {c:3}, cap {str(cap):>14}, largest signed numerator upper integer {arr.max()}",
            flush=True,
        )
        assert arr.max() < 0
        total += len(arr)
    assert total == 14 * 2**18
    print("PASS, field tests =", total)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions")
    owner, rs, rad, Q, shifts = make(POINT)
    odds_bound()
    print("Q =", Q, "and residual approximation error < 1e-9")
    field_bounds(owner, rs, shifts)
    print("PASS. For r =", POINT, ", q >= (2e-7 - 1e-9)/Q > 9e-8.")
