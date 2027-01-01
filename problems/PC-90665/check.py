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

# Independent rational check of the trial in #12639, equation (2).
u = F(22, 100)
v = 1 - u*u  # cos(theta)^2
C = F(3, 8) * (-v**5 - u**4*v**3 + F(2, 5)*u**2*v**4)
S2 = (F(9, 8)*u)**2 * v**5 * F(24, 25)
trial_cap = -F(501, 1000)
# Trial energy = C - sqrt(S2).
assert C > trial_cap and (C - trial_cap)**2 < S2
print("Trial (2) in #12639 is below -0.501")

ilo, ihi = F(33522, 10000), F(3353, 1000)
assert I - err > ilo and I + err < ihi
assert t - ilo < F(148, 1000) and t - ihi == F(147, 1000)
q = (t - F(3, 2)) / (t + 3)
beta = q * F(2, 3) * (t - ihi)
assert q == F(4, 13) and beta == F(196, 6500)
print("Projection factor =", q, "and combined factor beta =", beta)


def terms(m, ell):
    assert ell**2 < 3 * m**2 - F(1, 2)
    assert F(3, 20) < ell < F(1, 2)
    assert F(65, 100)**2 < 2 * ell**2
    p0 = (1 + ell) / 3
    base = -3*t/4 + (t - F(3, 2))*m*m + ilo*p0
    d = F(148, 1000) * (1 - 2*p0)
    assert d > 0
    return base, d


def bins(m, ell):
    base, d = terms(m, ell)
    for i in range(5000):
        a, b = F(i, 10000), F(i + 1, 10000)
        G = 0
        if b <= F(1, 20):
            c = F(1, 4) - (ell - 3*b)**2 / 2
            G = max(0, ell**2 - 4*c*c)
        yield base + (t+3)*a*a - d*b + beta*G


# The previous radius is not certified by this argument. The reviewer's
# fallback works even with the original, coarser length estimate.
old_ell = F(4662, 10000)
assert min(bins(F(489, 1000), old_ell)) < trial_cap
assert min(bins(F(4908, 10000), old_ell)) > trial_cap
print("Original length cut: 0.489 fails this test, 0.4908 passes")

m, ell = F(4897, 10000), F(4684, 10000)
base, d = terms(m, ell)
target = -F(5005, 10000)
assert target > trial_cap
# Analytic bound on [0, 1/20] via a quadratic minorant.
c0 = F(1, 4) - ell**2/2
A2 = t + 3 - 36*beta*ell**2
A1 = d + 24*beta*ell*c0
A0 = base + beta*(ell**2 - 4*c0*c0)
assert A2 > 0 and A0 - A1**2/(4*A2) > target
# On [1/20, 1/2] the cross term is dropped and the rest increases.
assert 2*(t+3)/20 > d and base + (t+3)/400 - d/20 > target
print("At m = 0.4897 both analytic bounds exceed -0.5005")

# Separate interval check using the unexpanded G(s).
vals = list(bins(m, ell))
lo = min(vals)
j = vals.index(lo)
assert len(vals) == 5000 and lo > target
print("5000 rational bins passed. Minimum at", j, "/ 10000 (left endpoint)")
print("Minimum lower bound =", lo)
