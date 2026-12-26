"""PC-3763. Finite cross-checks of orbit, dressing witness and constraints."""
from cmath import exp, pi
from math import sqrt
from itertools import product

# Degree 4 and degree 16 share b_1,b_2,b_3.
bits = (0, 0, 1, 1, 1) + (0,) * 10


def layer(x, n):
    for start in (0, 1):
        for i in range(start, n - 1, 2):
            a, b = (x >> i) & 1, (x >> (i + 1)) & 1
            x ^= ((a ^ b ^ (a & bits[i])) << i) | ((b ^ a) << (i + 1))
    return x


def orbit(n):
    x, points, used = 1, [], set()
    while x not in used:
        points.append(x)
        used.add(x)
        x = layer(x, n)
    assert x == 1 and len(used) == 2**n - 1 and 0 not in used
    assert layer(0, n) == 0
    print(f"active n={n} nonzero orbit={len(points)}")
    return points


for size in (1, 4, 16):
    orbit(size)

# Directly form each eigenvector and evaluate each matrix element.
xs = [1]
while layer(xs[-1], 4) != 1:
    xs.append(layer(xs[-1], 4))
N = len(xs)
alpha = 2 * pi * (sqrt(2) - 1)
columns = []
for k in range(N):
    lam = exp(1j * (8 * alpha + 2 * pi * k) / N)
    assert abs(1 - lam) > 1e-3
    col = [0j] * 16
    a = 1 / sqrt(N)
    for x in xs:
        col[x] = a
        a *= exp(1j * alpha * (x & 1)) / lam
    assert abs(a - col[1]) < 1e-13
    columns.append(col)

for v, w in product(range(16), repeat=2):
    if v == w == 0:
        continue
    diag = [sum(a[x] * a[x ^ v].conjugate() * (-1)**((w & x).bit_count())
                for x in xs) for a in columns]
    if not v:
        assert max(abs(z + 1 / N) for z in diag) < 1e-13
    else:
        assert abs(sum(abs(z)**2 for z in diag) - (N - 1) / N) < 1e-13
print("n=4 phase closure, splitting and all 255 Pauli tests passed at 1e-13")

# Exact orthogonality test on a graph state. P(v,w)|G> is proportional
# to Z^(w + Gamma v)|G>, with distinct exponents giving orthogonal vectors.
n = 16
adj = [sum(1 << ((j + d) % n) for d in (1, -1, 4, -4)) for j in range(n)]
syndromes = {}
for j, v, w in product(range(n - 1), range(4), range(4)):
    key = w << j
    for i in range(2):
        if (v >> i) & 1:
            key ^= adj[j + i]
    label = (v << j, w << j)
    assert syndromes.setdefault(key, label) == label
assert len(syndromes) == 1 + 3 * n + 9 * (n - 1)
print("n=16 range 2 graph witness Gram rank including identity =", len(syndromes))

for length in range(1, 65):
    masks = [()]
    for j in range(length, 0, -1):
        masks = [(a,) + m for m in masks for a in (0, 1)
                 if a == (1 if j in (1, 4, 16, 64) else m[0] if m else 0)]
    active = max(k for k in (1, 4, 16, 64) if k <= length)
    assert masks == [(1,) * active + (0,) * (length - active)]
print("L=1..64 unique activity prefix, including right cuts at markers")
