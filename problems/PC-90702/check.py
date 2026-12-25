"""Exact normalization checks for the alternating-mass hard-point proof."""
from fractions import Fraction as Q
from itertools import product


def conditional(n, start, b):
    masses = [1, 3] * (n // 2)
    labels = {(start + i) % n for i in range(b)}
    outside = [m for j, m in enumerate(masses) if j not in labels]
    vb = {j: Q((3*j + b) % 7 - 3, 10) for j in labels}
    p = -sum(masses[j] * vb[j] for j in labels)
    ub = sum(masses[j] * vb[j] ** 2 for j in labels)
    mass = sum(outside)
    mu = p / mass
    lam = (n - ub - p**2 / mass) / (len(outside) - 1)
    assert lam > 0
    total = Q(0)
    for m in outside:
        var = lam * (Q(1, m) - Q(1, mass))
        total += m * ((mu**3 + 3*mu*var)/2 - Q(3, 4)*mu)
    rhs = mu * (Q(3, 4)*(2*n - mass) - Q(3, 2)*ub - p**2/mass)
    assert total == rhs


def static(n):
    # E[v_i^3 v_j^3] has 9 pairings with one cross-pair and
    # 6 with three cross-pairs, times a common spherical factor.
    factor = Q(n**3, (n-1)*(n+1)*(n+3))
    c = Q(0)
    for m, k in product((1, 3), repeat=2):
        off = -Q(1, 2*n)
        a, b = Q(1, m) + off, Q(1, k) + off
        diag = (n//2 if m == k else 0)
        for count, cross in ((diag, a), ((n//2)**2 - diag, off)):
            c += count * m * k * (9*a*b*cross + 6*cross**3)
    return c * factor / (4*n)


if __name__ == "__main__":
    cases = list(product(range(10, 60, 2), (0, 1), range(1, 6)))
    for case in cases:
        conditional(*case)
    print("conditional identity cases", len(cases))
    for n in [4, 10, 100, 10000, 1000000]:
        print("N", n, "C_N(0)", format(float(static(n)), ".10f"))
    assert abs(static(1000000) - Q(11, 8)) < Q(1, 100000)
