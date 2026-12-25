"""Independent finite-shell row construction from integer certificate vectors."""

import json
from collections import defaultdict
from functools import cache
from fractions import Fraction as F
from itertools import permutations, combinations, product
from math import comb, prod
from pathlib import Path
import numpy as np

norm = lambda x: sum(map(abs, x))
add = lambda a, b: tuple(x + y for x, y in zip(a, b))
O = (0, 0, 0)
S = sorted(
    (x for x in product(range(-2, 3), repeat=3) if norm(x) <= 2), key=lambda x: (norm(x), x)
)


def mask(A):
    return sum(1 << S.index(t) for t in set(A))


rotations = [
    [S.index(tuple(y * x[j] for y, j in zip(sign, perm))) for x in S]
    for perm in permutations(range(3))
    for sign in product((-1, 1), repeat=3)
]


@cache
def orbit(a):
    assert 0 <= a < 1 << 25
    ix = [i for i in range(25) if a >> i & 1]
    return sorted(set(sum(1 << p[i] for i in ix) for p in rotations))


def rep(a):
    return orbit(a)[0]


def words():
    """Least image of each shell word under signed permutations and global flip."""
    images = np.arange(2**18, dtype=np.int64)
    a = np.arange(512, dtype=np.int64)
    for p in rotations:
        t = [sum(((a >> j) & 1) << (p[k + j] - 7) for j in range(9)) for k in (7, 16)]
        v = t[0][None, :] + t[1][:, None]
        images = np.minimum(images, np.minimum(v.ravel(), 2**18 - 1 - v.ravel()))
    reps, own = np.unique(images, return_inverse=True)
    assert len(reps) == 3236 and np.array_equal(reps[own], images)
    return reps, own


def shape(a):
    A = [S[i] for i in range(25) if a >> i & 1]
    return sorted(tuple(x - y for x, y in zip(pt, min(A))) for pt in A)


def translations(rows, R):
    for a, b, v in rows:
        assert a.bit_count() % 2 == 0 and a.bit_count() == b.bit_count()
        assert 0 < a < 2**25 and 0 < b < 2**25
        assert any(shape(j) == shape(b) for j in orbit(a))
        R[rep(a)] -= v
        R[rep(b)] += v


def spectral(rows, c0, R):
    """Use Qiu Table 4 and Certificate 6.6. Integral numerators have denominator 10**18."""
    w = dict(rows)
    vals = {
        29: (1, 1, 2126, -119, -119, 2110, 80969192552320727),
        33: (-1, -1, 1722, 1417, 1417, 1421, 6673088821306827),
        35: (1, -1, 1772, 1322, 1479, 1387, 24027497160169481),
        69: (1, 1, 2090, -330, -330, 2101, 83985141451046847),
    }
    x, y, z = (1, 0, 0), (0, 1, 0), (0, 0, 1)

    def mul(p, q):
        d = defaultdict(int)
        for a, b in product(p, q):
            d[add(a, b)] += p[a] * q[b]
        return d

    polys = {}
    for i, (sx, sy, a, b, c, d, j) in vals.items():
        p = {O: a, x: b, y: c, z: d}
        polys[i] = (mul(mul({O: 1, x: sx}, {O: 1, y: sy}), mul(p, p)), j)
    p = {
        O: -1653,
        x: -613,
        y: -613,
        z: -613,
        add(x, x): 609,
        add(y, y): 609,
        add(z, z): 609,
        add(x, y): 1159,
        add(y, z): 1159,
        add(z, x): 1159,
    }
    polys[32] = mul(p, p), 6860377629124312
    assert set(w) == set(polys) and min(w.values()) >= 0
    total = defaultdict(F)
    J = F()
    for i, (p, j) in polys.items():
        d = defaultdict(int)
        for k, v in p.items():
            d[tuple(sorted(k))] += v
        scale = sum(map(abs, d.values()))
        assert scale == {29: 63936016, 32: 70605774, 33: 59587922, 35: 64763232, 69: 49871844}[i]
        for k, v in d.items():
            total[k] += F(v, scale) * w[i]
        J += F(j, 10**18) * w[i]
    Q = sum(total.values())
    R[0] += J * c0
    total[z] += 2 * J
    for (i, j, k), v in total.items():
        for a, b, c in product(range(i + 1), range(j + 1), range(k + 1)):
            shift = i - 2 * a, j - 2 * b, k - 2 * c
            start = next(t for t in S if add(t, shift) in S)
            mon = rep(mask([start, add(start, shift)])) if shift != O else 0
            R[mon] -= v * F(comb(i, a) * comb(j, b) * comb(k, c), 2 ** (i + j + k))
    return Q


def reflections(rows, c0, R):
    """Bond reflection with at most one transported spin on each side."""
    flip = lambda t: (1 - t[0], t[1], t[2])
    right = [x for x in S if x[0] >= 1 and flip(x) in S]
    left = [x for x in S if x[0] == 0 and flip(x) in S]
    patterns = [(None, a) for j in (1, 3, 5) for a in combinations(right, j)]
    patterns.extend((p, a) for p in left for j in (0, 2) for a in combinations(right, j))
    terms = [
        (p, mask(a), mask(map(flip, a)), mask([p]) if p else 0, mask([flip(p)]) if p else 0)
        for p, a in patterns
    ]
    assert len(terms) == 112
    for vec, w in rows:
        assert w > 0 and len(vec) == 112
        denom = sum(x * x for x in vec)
        m = defaultdict(int)
        n = defaultdict(int)
        for i, (p, a, _, b, _) in enumerate(terms):
            for j, (q, _, x, _, y) in enumerate(terms):
                h = vec[i] * vec[j]
                shared = p is not None and q == p
                m[rep(a ^ x ^ b ^ y)] += -h if shared else h
                if shared:
                    n[rep(a ^ x)] += h
        for t in set(m) | set(n):
            R[t] += F(w, denom) * (m[t] + c0 * n[t])


def free(r, t):
    """Integer tensor elimination on Qiu's 92-vertex free comparison graph."""
    pts = [
        u
        for u in product(range(-3, 4), repeat=3)
        if norm(u) in (2, 3) or sorted(map(abs, u)) in ([0, 1, 3], [0, 2, 2])
    ]
    edges = [
        (a, b) for a, b in combinations(pts, 2) if sum(abs(i - j) for i, j in zip(a, b)) == 1
    ]
    assert len(pts) == 92 and len(edges) == 150
    bond = np.array([[r.numerator, r.denominator], [r.denominator, r.numerator]], dtype=object)
    fac = [(set(e), bond) for e in edges] + [
        ({x}, np.array([1, -1], dtype=object)) for i, x in enumerate(S[7:]) if t >> i & 1
    ]
    todo = set(pts)
    while todo:
        conn = {x: set() for x in todo}
        for A, _ in fac:
            for x in A:
                conn[x].update(A)
        a = min(todo, key=lambda x: (len(conn[x]), x))
        todo.remove(a)
        block = sorted(conn[a])
        val = 1
        for A, tbl in fac:
            if a in A:
                val = val * tbl.reshape(tuple(2 if x in A else 1 for x in block))
        fac = [(A, tbl) for A, tbl in fac if a not in A]
        fac.append((conn[a] - {a}, val.sum(axis=block.index(a))))
    return prod(v for _, v in fac)


def interior(r, reps, grid):
    """All 128 monomials on the star, conditioning on the center sign first."""
    b, a = r.denominator, r.numerator
    tot = [a ** (6 - i) * b**i + b ** (6 - i) * a**i for i in range(7)]
    mag = [a ** (6 - i) * b**i - b ** (6 - i) * a**i for i in range(7)]
    adj = [
        mask(x for x in S[7:] if norm(tuple(a - b for a, b in zip(u, x))) == 1) >> 7
        for u in S[1:7]
    ]
    assert all(t.bit_count() == 5 for t in adj)
    Z = []
    spins = []
    for word in map(int, reps):
        plus, minus = ([1], [1])
        for v, m in enumerate((plus, minus)):
            for t in adj:
                j = (word & t).bit_count() + v
                m[:] = [k * x for k in (tot[j], mag[j]) for x in m]
        z = plus[0] + minus[0]
        Z.append(z)
        spins.append([((x + sg * y) * grid) // z for x, y in zip(plus, minus) for sg in (1, -1)])
    assert all(-grid <= k <= grid for row in spins for k in row)
    return Z, np.array(spins, dtype=np.int64).T


def make(r):
    rows = json.loads(Path(__file__).with_name("weights.json").read_text())
    assert r > 1 and isinstance(r, F)

    def integers(t):
        return all(integers(x) for x in t) if isinstance(t, list) else type(t) is int

    assert all(integers(v) for v in rows.values())
    c0 = 2 + 4 / (r * r - 1)
    R = defaultdict(F)
    translations(rows["tr"], R)
    Q = spectral(rows["spectral"], c0, R) / rows["den"]
    reflections(rows["refl"], c0, R)
    assert 0 < Q < 2 and rows["den"] > 0
    reps, own = words()
    grid = 1 << 44
    Z, spins = interior(r, reps, grid)
    assert np.max(abs(spins)) <= grid
    signs = np.array([1 - 2 * (i.bit_count() % 2) for i in range(2**18)], dtype=np.int64)

    def mean(a):
        assert a.bit_count() % 2 == 0 and a == rep(a)
        return sum(signs[(x >> 7) & reps] * spins[x & 127] for x in orbit(a)) * (
            48 // len(orbit(a))
        )

    # Truncate each aggregated normalized monomial coefficient toward zero.
    approx = np.zeros(len(reps), dtype=object)
    err = F()
    for a, v in R.items():
        coeff = v / rows["den"]
        approx += int(coeff * grid) * mean(a).astype(object)
        err += (1 + abs(coeff)) / grid
    unit = 48 * grid * grid
    # Deletion terms are evaluated exactly.
    gamma = {t: free(r, t) for t in {0} | {t for _, t, _ in rows["deletion"]}}
    assert min(gamma.values()) > 0
    d = np.zeros(len(reps), dtype=object)
    for a, t, w in rows["deletion"]:
        assert w > 0 and 0 <= a < 2**18 and 0 < t < 2**18
        d += w * (
            gamma[0] * mean(rep((a ^ t) << 7)).astype(object)
            - gamma[t] * mean(rep(a << 7)).astype(object)
        )
    unitD = 48 * grid * rows["den"] * gamma[0]
    lifted = [
        F(int(b), unit) + F(int(c) * 32 * min(Z), z * unitD) for b, c, z in zip(approx, d, Z)
    ]
    assert err < F(1, 10**9)
    print("Shell orbits:", len(reps), "monomials after grouping:", len(R))
    print(
        "Ceil(1e15 times residual error budget):", -(-(10**15) * err.numerator // err.denominator)
    )
    return own, lifted, err, Q, rows["shifts"]
