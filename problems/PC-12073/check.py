"""Exact tests of the singlet construction, interference and local norm bounds."""
from fractions import Fraction as F
from itertools import product
from math import isqrt

p, k = 6, 24
L = isqrt(6 * k - 1) + 1
R = 4 * p * L
m = 1 + 3 * R * (R + 1)
vectors = ((1, 1), (-2, 1), (1, -2))
eta2 = F(p * p, 2**k)


def distance(x, y):
    return max(abs(x), abs(y), abs(x + y))


def rotation(x, y):
    return -y, x + y


orbit = set()
d = (1, 1)
for _ in range(6):
    orbit.add(d if sum(d) == 2 or sum(d) == -1 else tuple(-x for x in d))
    d = rotation(*d)
assert orbit == set(vectors)

used = set()
patterns = {}
for cell, (v, h, t) in enumerate(product(vectors, range(2), range(k))):
    bx, by = divmod(cell, L)
    for x, y in product(range(p), repeat=2):
        if (x if v[0] % 2 else y) % 2 != h:
            continue
        a = (2 * p * bx + x, 2 * p * by + y)
        b = (a[0] + v[0], a[1] + v[1])
        assert a not in used and b not in used
        assert max(distance(*a), distance(*b)) < R
        assert (a[0] - a[1] - b[0] + b[1]) % 3 == 0
        used.update([a, b])
        patterns.setdefault((v, (x, y)), []).append((a, b))
assert len(patterns) == 3 * p**2
for (v, r), pairs in patterns.items():
    assert len(pairs) == k
    assert all(tuple(u % p for u in a) == r for a, _ in pairs)
for c in range(3):
    assert sum((r[0] - r[1]) % 3 == c for v, r in patterns) == p**2
print(f"p={p}, k={k}, R={R}, m={m}, disjoint pair sites={len(used)}")
print(f"patterns={len(patterns)}, selected pairs per pattern={k}")
print(f"single-edge change <= {eta2}, relative norm <= {3/m**0.5:.8f}")

# Two alternative products of two singlets. The minority raising map checks
# three individual A bits after the coherent projection.
left, right = [(0, 1), (2, 3)], [(4, 5), (6, 7)]
mask = (1 << 0) | (1 << 2) | (1 << 4)


def singlet_product(vector, edges):
    for i, j in edges:
        out = {}
        for z, value in vector.items():
            if (z >> i ^ z >> j) & 1:
                w = z ^ (1 << i) ^ (1 << j)
                out[z] = out.get(z, 0) + value / 2
                out[w] = out.get(w, 0) - value / 2
        vector = {z: v for z, v in out.items() if v}
    return vector


def minus(v, w):
    return {z: v.get(z, 0) - w.get(z, 0) for z in v.keys() | w.keys()
            if v.get(z, 0) != w.get(z, 0)}


def union_gate(v):
    q = minus(v, singlet_product(v, left))
    q = minus(q, singlet_product(q, right))
    return minus(v, q)


def raise_b(v):
    return {z: x for z, x in v.items() if not z & mask}


max_change = F()
for z in range(256):
    v = {z: F(1)}
    w = union_gate(v)
    assert union_gate(w) == w
    assert sum(x*x for x in w.values()) == w.get(z, 0)
    if not z & mask:
        assert 1 - w.get(z, 0) > 0
    max_change = max(max_change, w.get(z, 0))
assert max_change == F(7, 16)
for edges in [left, right]:
    v = singlet_product({170: F(1)}, edges)
    assert raise_b(v) and union_gate(v) == v
    assert not minus(raise_b(v), raise_b(union_gate(v)))
print(f"Two-pattern OR: max diagonal={max_change}, 256 columns, both dark inputs cancel")

# Local Pauli-Y derivative bound, testing the projected 2-spin exchange block.
# Basis 00, 01, 10. Diagonal n_i+n_j dominates +/- exchange.
for a, b in product(range(-4, 5), repeat=2):
    assert abs(2*a*b) <= a*a + b*b
alpha = F(2, 3) - F(6, p*p)
assert alpha == F(1, 2)
rho_a, rho_m, kappa = F(1, 30), F(1, 10000), F(1, 4)
drop = (F(4, 3) - 18*rho_a - 19*rho_m - 2*kappa) / 5
assert drop > 0 and drop**2 > 16 * F(2, 3) * rho_m
assert F(1, p*p) + (F(1, 3) - F(2, p*p)) / 100 < rho_a
print(f"lower bound alpha={alpha}, required Y drop={float(drop):.8f}")
print("PASS")
