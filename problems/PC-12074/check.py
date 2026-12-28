"""Exact arithmetic checks of the detuning rectangle and square-torus inputs."""
from fractions import Fraction as F
from itertools import combinations

v = F(6, 5)**6
B = 4 * v
e_min = v / 8
f = F(1, 5)
i = F(13, 10)
w, b = F(1, 25), F(3, 100)
sep = F(1, 100)

# Hard model. Lower bounds for sqrt(1+x^2) at the worst endpoints.
assert F(164, 100)**2 < 1 + i**2
up = (F(164, 100) - i) / 4 - w - b
down = (1 - f) / 4 - f / 2 - w - b
assert min(up, down) > sep
print(f"Hard: K/N separation > {float(up):.8f} increasing, > {float(down):.8f} decreasing")
d = F(115, 1000)
lower = F(10065, 10000)
assert lower**2 < 1 + d*d
g = (lower - d) / 4 - w - b
amplitude = (d / 2) / (d / 2 + 2*g)
assert g == F(152875, 1000000)
assert amplitude < F(159, 1000) and amplitude**2 < F(26, 1000)
print(f"Hard f=0, i=-0.115: minimum step amplitude <= {float(amplitude):.8f}")

# Soft model. The coefficient of e is positive throughout the rectangle.
a0, a1 = 1 + f / B, 1 - i / B
assert 1 / a0 > 1 / (4 * a1)
low = (e_min / 4 + F(1, 4) + i / 4 + b) / a1
high = (e_min + F(1, 2) - w) / a0
assert high - low > sep
print(f"Soft: K/N separation >= {float(high - low):.8f} at worst corner")
print(f"Diagonal tail lower bound on e = {float(e_min):.8f}, B = {float(B):.8f}")

L = 4
N = L**2
sites = range(N)


def r2(x, y):
    return sum(min((a - b) % L, (b - a) % L)**2
               for a, b in zip(divmod(x, L), divmod(y, L)))


pairs = [(1 << x | 1 << y, r2(x, y)) for x, y in combinations(sites, 2)]
edges = [ij for ij, d in pairs if d == 1]
assert len(edges) == 2 * N
hard = 0
for z in range(1 << N):
    m = z.bit_count()
    occupied = sum(ij & z == ij for ij in edges)
    empty = sum(ij & z == 0 for ij in edges)
    assert occupied - empty == 4 * m - 2 * N
    if not occupied:
        hard += 1
        assert 2 * m <= N
print(f"4x4: bond identity on {1 << N} strings, {hard} independent sets")

# Variational y = 1/2, using all 2^8 signs (-1)^m on one sublattice.
A = [x for x in sites if sum(divmod(x, L)) % 2 == 0]
cb = sum(1 << x for x in A)
sub = {sum(1 << x for j, x in enumerate(A) if mask >> j & 1)
       for mask in range(1 << len(A))}
assert len(sub) == 256 and cb in sub
for name, select in (("pure", set()), ("V2", {2}), ("full", {d for _, d in pairs})):
    dd = [(ij, v / d**3) for ij, d in pairs if d in select]

    def diag(z):
        return sum((u for ij, u in dd if z & ij == ij), F(0))

    e = diag(cb) / N
    if name != "pure":
        assert e >= e_min
    amp = {z: (-1)**z.bit_count() for z in sub}
    expectation = sum(diag(z) - i * z.bit_count()
                      + sum(amp[z] * amp.get(z ^ (1 << x), 0) for x in sites) * F(1, 2)
                      for z in sub) / (N * len(sub))
    assert expectation == e / 4 - i / 4 - F(1, 4)
    print(f"4x4 {name}: e = {float(e):.8f}, trial E/N = {float(expectation):.8f}")
print("PASS")
