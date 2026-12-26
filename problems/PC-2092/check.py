"""Local exponential moment and stopping-scale checks, using only stdlib."""
from itertools import product
from math import exp, fsum, lgamma, log, sqrt


def poisson(n, j):
    return exp(-n + j * log(n) - lgamma(j + 1))


# Scalar compensated Poisson component with unit marks and mean count n.
for n in (1, 4, 16, 64, 256):
    cap = 4 * n
    a = 0.03
    moment = 1 + fsum(poisson(n, j) * (exp(a * (j - n)**2 / n) - 1)
                      for j in range(cap + 1))
    assert 1 < moment < 1.2
    for t in (-0.5, 0.25, 0.75):
        direct = fsum(poisson(n, j) * exp(t * (j - n) / sqrt(n))
                      for j in range(8 * n + 55))
        identity = n * (exp(t / sqrt(n)) - 1 - t / sqrt(n))
        assert abs(log(direct) - identity) < 2e-12
        assert identity <= 2 * t**2
    print(f"n={n:3d} capped moment={moment:.7f} compensation OK")

# Patches of 3 x 3 cells on odd and even periodic meshes.
for m in (7, 10, 17, 24):
    colors = {}
    offsets = list(product(range(-2, 3), repeat=2))
    for i, j in product(range(m), repeat=2):
        used = {colors.get(((i + a) % m, (j + b) % m)) for a, b in offsets}
        colors[i, j] = min(set(range(25)) - used)
    for (i, j), c in colors.items():
        for a, b in offsets:
            if a or b:
                assert colors[(i + a) % m, (j + b) % m] != c
    print(f"mesh={m:2d} colors={max(colors.values()) + 1} disjoint OK")

# Strip constants from the two errors to distinguish their thresholds.
for p in (0.4, 0.5, 0.6):  # R^d = N^{-p}
    N = 10**12
    volume = N**(-p)
    H = 1 / volume + log(2*N)
    assert H/N < 1e-4
    assert (H/(N*volume) < 0.1) == (p < 0.5)
    print(f"volume exponent={p:.1f} H/N={H/N:.5g} H/n={H/(N*volume):.5g}")
