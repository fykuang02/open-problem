from itertools import product
from math import pi, sqrt
from fractions import Fraction as F

# Square of side three, boundary signs grouped by sides. exp(2 beta)=2.
outer = (0, 1, 2, 6, 7, 8, 0, 3, 6, 2, 5, 8)
edges = [(i, i+j) for i in range(9) for j in (1, 3)
         if i+j < 9 and (j != 1 or i % 3 != 2)]
states = 1 << 12
bits = range(12)
a = [[0]*18 for _ in range(states)]
for s in product((0, 1), repeat=9):
    mask = sum(s[x] << j for j, x in enumerate(outer))
    w = 1 << sum(s[x] == s[y] for x, y in edges)
    for x in range(9):
        if x == 4 or s[x]:
            a[mask][9*s[4]+x] += w

# Contract a [2,1;1,2] matrix on each boundary index.
for j in bits:
    for z in range(states):
        if z >> j & 1:
            continue
        h = z ^ (1 << j)
        low, high = a[z], a[h]
        a[z] = [2*i+k for i, k in zip(low, high)]
        a[h] = [i+2*k for i, k in zip(low, high)]


def diff(row, x):
    return 2*(F(row[x+9], row[13])-F(row[x], row[4])) if x != 4 else F(2)


m = [F(r[13]-r[4], r[13]+r[4]) for r in a]


def tanh(k):
    return (F(2)**k-1)/(F(2)**k+1)


u = min((tanh(k+1)-tanh(k-1))/2 for k in (-3, -1, 1, 3))
t = tanh(2)
for z, row in enumerate(a):
    D = [diff(row, x) for x in range(9)]
    for x, y in edges:
        assert D[x] >= u*D[y] and D[y] >= u*D[x]
    for j, x in enumerate(outer):
        sign = 2*(z >> j & 1)-1
        ex = 2*F(row[x+9]+row[x], row[4]+row[13])-1
        change = t*(1-m[z]**2)*D[x]/(2*(1-sign*t*ex))
        assert m[z]-m[z ^ (1 << j)] == sign*change
print('exact reweightings', states*12, 'ordered comparison u', u)

f = [int(v >= F(1, 10)) for v in m]
p = sum(f)/states
piv = [sum(f[z] != f[z ^ (1 << j)] for j in bits) for z in range(states)]
rhs = pi/4*sum(map(sqrt, piv))/states
assert p*(1-p) <= rhs
print('threshold variance', round(p*(1-p), 8), 'Boolean upper bound', round(rhs, 8))


def block(z, j):
    return (z >> (3*j)) & 7


def step(z, j):
    return z if block(z, j) else z | (2 << (3*j))


def count(z):
    return sum((block(z, j) == 2)-(block(z, j) == 0) for j in range(4))


incoming = [0]*states
for z in range(states):
    for j in range(4):
        y = step(z, j)
        incoming[y] += 1
        assert m[y] >= m[z]
assert all(v == 4+count(z) for z, v in enumerate(incoming))
assert max(incoming) <= 8
print('incoming mass formula checked on', states, 'states')

# Adjacent perimeter vertices in cyclic order. Site 4 is the center.
perim = (0, 1, 2, 5, 8, 7, 6, 3)
seen = {}
Z = [row[4]+row[13] for row in a]
cuts = 0
for mask in range(1, 1 << 9):
    def bit(i):
        return mask >> i & 1
    stubs = tuple(bit(i) ^ bit(j) for i, j in zip(perim, perim[1:]+perim[:1]))
    A = sum(bit(v) << j for j, v in enumerate(outer))
    representative = min(A, A ^ (states-1))
    assert seen.setdefault(stubs, representative) == representative
    cut = [(i, j) for i, j in edges if bit(i) != bit(j)]
    # For selected cuts verify the injection, including the boundary weights.
    if mask in (16, 1, 27, 56, 195, 341, 396):
        for conf in range(512):
            def sat(x, i, j):
                return ((x >> i) ^ (x >> j)) & 1 == 0
            if any(sat(conf, i, j) for i, j in cut):
                continue
            g = conf ^ mask
            gain = sum(sat(g, i, j)-sat(conf, i, j) for i, j in edges)
            assert gain == len(cut)
            for ext in (0, 190, 1739, 4095):
                def surface(x, y):
                    return sum(((x >> v) ^ (y >> i)) & 1 for i, v in enumerate(outer))
                assert surface(g, ext ^ A) == surface(conf, ext)
                assert Z[ext ^ A] == Z[ext ^ representative]
                cuts += 1
print('perimeter endpoint patterns', len(seen), 'cut injection comparisons', cuts)

# The incoming upper bound by the degree for moves between nested slabs.
for j in range(1, 20):
    inner = {z for z in range(states) if abs(m[z]) < F(j, 20)}
    layer = {z for z in range(states) if F(j, 20) <= abs(m[z]) < F(j+1, 20)}
    out = sum(z ^ (1 << i) in inner for z in layer for i in bits)
    inc = sum(z ^ (1 << i) in layer for z in inner for i in bits)
    assert out == inc <= len(inner)*len(bits)
print('slab double counts', 19)
