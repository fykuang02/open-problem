"""Deterministic checks for lattice span, tilt, bridge and asymptotic algebra.
No critical inputs or random draws. Standard library only.
"""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, factorial, pi, prod, sqrt


def cube_check(d):
    pts = list(product([0, 1], repeat=3))
    edges = [(i, j) for i, j in combinations(range(8), 2)
             if sum(a != b for a, b in zip(pts[i], pts[j])) == 1]
    marks = [i for i, p in enumerate(pts) if d == 3 or p[2] == 0]
    n = len(marks)
    counts, tilted = (defaultdict(int) for _ in range(2))
    # Free 2^3 cube, e^(2 beta)=2. Tilt e^(2h)=3 on marked sites.
    for spin in product([-1, 1], repeat=8):
        weight = 2**sum(spin[i] == spin[j] for i, j in edges)
        left, right = (sum(spin[i] for i in marks if pts[i][0] == x)
                       for x in range(2))
        k = left + right
        counts[k, left] += weight
        tilted[k, left] += weight * 3**((k+n)//2)
    assert set(k for k, _ in counts) == set(range(-n, n+1, 2))
    for k in range(-n, n+1, 2):
        lefts = [l for total, l in counts if total == k]
        den = sum(counts[k, l] for l in lefts)
        den_h = sum(tilted[k, l] for l in lefts)
        for l in lefts:
            assert (k-l-n//2) % 2 == 0
            assert Q(counts[k, l], den) == Q(tilted[k, l], den_h)
    # Span-two Fourier projection of the marked total, via exact cyclic roots.
    # The averaged power is one precisely at exponent zero mod n+1.
    for k in range(-n, n+1, 2):
        proj = sum(c for (m, l), c in counts.items() if ((m-k)//2) % (n+1) == 0)
        assert proj == sum(c for (m, l), c in counts.items() if m == k)
    print("cube d=%d: %d totals, tilt invariance and lattice projection OK" % (d, n+1))


def bridge_check():
    # Uniform independent spins conditioned on n_plus: multivariate hypergeometric.
    n, n_plus = 36, 27
    groups = [5, 11, 20]
    den = comb(n, n_plus)
    mu = [Q(n_plus*g, n) for g in groups]
    cov = [[Q() for _ in groups] for _ in groups]
    mass = Q()
    for counts in product(*(range(g+1) for g in groups)):
        if sum(counts) != n_plus:
            continue
        p = Q(prod(comb(g, a) for g, a in zip(groups, counts)), den)
        mass += p
        for i, x in enumerate(counts):
            for j, y in enumerate(counts):
                cov[i][j] += p*4*(x-mu[i])*(y-mu[j])
    assert mass == 1
    v = Q(4*n_plus*(n-n_plus), n)
    for i, g in enumerate(groups):
        for j, h in enumerate(groups):
            target = (Q(g, n)*(i == j) - Q(g*h, n*n))*Q(n, n-1)
            assert cov[i][j]/v == target
    print("hypergeometric bridge: covariance and n/(n-1) correction exact")


def correction_check():
    # Formal exponential of cubic through quintic, integrated against N(0,1).
    terms = {}
    for a, b, c in product(range(4), repeat=3):
        if a + 2*b + 3*c > 3:
            continue
        power = 3*a + 4*b + 5*c
        if power % 2:
            continue
        moment = prod(range(1, power, 2)) * (-1)**(power//2)
        denom = prod(factorial(j)**k*factorial(k) for j, k in zip((3, 4, 5), (a, b, c)))
        terms[a, b, c] = Q(moment, denom)
    assert terms == {(0, 0, 0): 1, (0, 1, 0): Q(1, 8), (2, 0, 0): -Q(5, 24)}
    for j in range(1, 10):
        p = 1 + Q(j, 10)
        assert (p-2)*(p-3)/8 - 5*(p-2)**2/24 == (2-p)*(2*p-1)/24
    print("integrated saddle coefficients", terms)


def binomial_check():
    # Under the saddle the tilted success probability is 3/4.
    # v=3n/4, kappa3=-v, kappa4=-v/2 for spins +/-1.
    scaled = []
    for n in (32, 64, 128, 256, 512, 1024):
        v = Q(3*n, 4)
        exact = Q(comb(n, 3*n//4)*3**(3*n//4), 4**n)
        correction = -Q(13, 48)/v
        ratio = float(exact)*sqrt(2*pi*float(v))/2
        err = float(ratio - 1 - float(correction))
        scaled.append(n**2*err)
        print("n=%4d   n*(ratio-1)=% .8f   n^2*residual=% .8f" %
              (n, (ratio-1)*n, scaled[-1]))
    assert max(map(abs, scaled)) < 0.08
    assert abs(scaled[-1] - 0.5*(13/36)**2) < 0.001


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O or -OO to enable all checks.")
    cube_check(2)
    cube_check(3)
    bridge_check()
    correction_check()
    binomial_check()
