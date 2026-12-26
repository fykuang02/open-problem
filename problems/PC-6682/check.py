"""Mark and color enumeration, Mellin integrals and positivity test."""
from itertools import product
from math import exp, expm1, gamma, log
from scipy.integrate import quad


def fragments(cycles, cuts):
    group = {}
    counter = 0
    for cyc in cycles:
        starts = [i for i, edge in enumerate(cyc) if cuts[edge]]
        if not starts:
            continue
        i = starts[0]
        for j in range(len(cyc)):
            edge = cyc[(i+j) % len(cyc)]
            if cuts[edge]:
                counter += 1
            group[edge] = counter-1
    return group, counter


def enumerate_marks(same, rates):
    # Each cut variable denotes at least one mark in the unit interval
    # preceding a site. Subfragments without sampled sites can be omitted.
    n = len(rates)
    k = 3
    cycles = [range(n)] if same else [range(k), range(k, n)]
    a = b = 0.
    for cuts in product((0, 1), repeat=n):
        p = 1.
        for cut, rate in zip(cuts, rates):
            p *= -expm1(-rate) if cut else exp(-rate)
        group, m = fragments(cycles, cuts)
        if 0 in group and k in group:
            for signs in product((-1, 1), repeat=m):
                a += p/2**m
                b += p*signs[group[0]]*signs[group[k]]/2**m
    x = sum(rates[1:k+1]) if same else sum(rates[:k])
    y = sum(rates)-x
    target = expm1(-x)*expm1(-y)
    assert abs(a-b-target) < 2.e-13
    assert abs(a-(-expm1(-x-y) if same else target)) < 2.e-13
    print("same loop" if same else "two loops",
          "AA %.9f BB %.9f difference %.9f" % (a, b, a-b))


for rates in ([.23]*7, [.01, .07, .04, .6, .28, .13, .59]):
    for case in (True, False):
        enumerate_marks(case, rates)

# Dimensionless minimum length t>=1 with survival t^(-5/7),
# and longer/shorter ratio b. Integrate in log length.
alpha = 5/7
for b in (1., 3., 30.):
    const = gamma(1-alpha)*(1+b**alpha-(1+b)**alpha)
    prev = None
    print("ratio", b, "limiting coefficient %.7f" % const)
    for ell in (4., 8., 12., 16.):
        def integrand(u):
            t = exp(u)
            return alpha*exp(-alpha*u)*expm1(-t)*expm1(-b*t)
        scaled = quad(integrand, -ell, 60., epsabs=1.e-12)[0]
        if prev is not None:
            slope = alpha-log(scaled/prev)/4
            print("  -log(rate)", ell, "coefficient %.7f slope %.7f" % (scaled, slope))
        prev = scaled
    assert abs(scaled-const) < 5.e-8
    assert abs(slope-alpha) < 1.e-5
print("reflection determinant normalized by C(r)^2:", "%.8f" % (3**.75-2**1.5))
assert 3**.75 < 2**1.5
