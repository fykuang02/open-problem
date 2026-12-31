from fractions import Fraction as F
from collections import defaultdict

t = F(7, 2)
# Integral of sqrt((t+gamma)(t+gamma shifted by K)).
z = {(0, 0): F(6, 13)}
for a in ((1, 0), (0, 1), (1, -1)):
    for s in (-1, 1):
        z[(s * a[0], s * a[1])] = F(-1, 13)
P = defaultdict(F)
power = {(0, 0): F(1)}
coef = F(1)
for k in range(26):
    for site, val in power.items():
        P[site] += coef * val
    coef *= F(2 * k - 1, 2 * (k + 1))
    nxt = defaultdict(F)
    for (x, y), v in power.items():
        for (a, b), w in z.items():
            nxt[x + a, y + b] += v * w
    power = nxt
I = (t + 3) * sum(
    v * v * (1 if (2 * x + y) % 3 == 0 else F(-1, 2)) for (x, y), v in P.items()
)
err = 2 * (t + 3) * abs(coef) * F(9, 13) ** 26 * F(13, 4)
assert I - err > F(33522, 10000) and I + err < F(3353, 1000)
print("3.3522 < I < 3.353")
m = F(489, 1000)
l = F(4662, 10000)
assert l * l <= 3 * m * m - F(1, 2)
p = (1 + l) / 3
base = -3 * t / 4 + 2 * m * m + F(33522, 10000) * p
values = []
for i in range(5000):
    a, b = F(i, 10000), F(i + 1, 10000)
    c = F(1, 4) - max(0, l - 3 * b) ** 2 / 2
    assert F(65, 100) ** 2 < 2 * l * l
    cross = max(0, l * l - 4 * c * c) if b <= F(1, 20) else 0
    values.append(
        base
        + (t + 3) * a * a
        - F(148, 1000) * (1 - 2 * p) * b
        + 4 / (t + 3) * F(2, 3) * F(147, 1000) * cross
    )
assert min(values) > -F(501, 1000)
print("conditioned energy above -0.501 on all 5000 bins")
