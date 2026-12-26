"""Exact examples for the bounded comparison scores. Standard library Python 3.10+.

Only small graphs and finite atomic measures are used here. No finite-size
extrapolation, critical data or random sampling. Run python -I -B -OO check_scales.py.
"""
from fractions import Fraction as F
from itertools import product
from math import prod


def check(value, message):
    if not value:
        raise ArithmeticError(message)


def rows(edges, n=8):
    """Compute the origin row twice, once by spins and once by odd subgraphs."""
    row = [F(0)] * n
    for spins in product((-1, 1), repeat=n):
        if spins[0] < 0:
            continue  # global flip
        w = prod((z for a, b, z in edges if spins[a] == spins[b]), start=F(1))
        for i in range(n):
            row[i] += w * spins[i]
    by_spins = [x/row[0] for x in row]

    sums = [F(0)] * (1 << n)
    sums[0] = F(1)
    for a, b, z in edges:
        flip = (1 << a) ^ (1 << b)
        t = (z - 1) / (z + 1)
        sums = [x + t * sums[j ^ flip] for j, x in enumerate(sums)]
    by_parity = [sums[1 ^ (1 << i)] / sums[0] for i in range(n)]
    check(by_spins == by_parity, "spin and high-temperature expansions")
    check(all(0 <= x <= 1 for x in by_spins), "correlation range")
    return by_spins


def kernel(x, M, p):
    return x**p / (M**p + x**p)


def score(atoms, M, p):
    """Compare direct ratios, normalized expectations and the inversion inequality."""
    terms = [mass * kernel(x, M, p) for x, mass in atoms]
    W = sum(terms)
    W2 = sum(mass * kernel(x, 2*M, p) for x, mass in atoms)
    ratio = sum(w*(M**p+x**p)/((2*M)**p+x**p) for w, (x, _) in zip(terms, atoms))/W
    check(F(1, 2**p) <= ratio <= 1 and ratio*W == W2, "thermal ratio")
    tail = sum(mass for x, mass in atoms if x >= M)
    check(tail <= 2*W, "tail lower estimate")
    for k in (F(3, 2), F(2), F(7)):
        later = sum(mass * kernel(x, k*M, p) for x, mass in atoms)
        check(later <= tail + 2*W/k**p, "tail upper estimate")
    return ratio, W


def bubble(x, u):
    return x*x * min(F(1), (x/u**2)**3)


def field_score(row, u):
    terms = [bubble(x, u) for x in row]
    z = sum(terms)
    zs = sum(bubble(x, u/2) for x in row)
    weights = [F(64) if x <= u*u/4 else F(1) if x >= u*u else (u*u/x)**3
               for x in row]
    ratio = sum(x*y for x, y in zip(terms, weights))/z
    check(1 <= ratio <= 64 and ratio*z == zs, "field score")
    return ratio, z


def loss(row, other, u):
    z = [max(x, y) for x, y in zip(row, other)]
    eps = max(abs(x - y) for x, y in zip(row, other))
    C = max(s**3 * sum(x >= s for x in r) for r in (row, other) for s in r)
    low = high = 0
    for x, y in zip(row, other):
        x, y = max(x, y), min(x, y)
        diff = bubble(x, u) - bubble(y, u)
        if x < u**3:
            check(diff <= 5*eps*u**(-6)*x**4, "small entries")
            low += 1
        else:
            check(diff <= 5*eps*u**(-3)*bubble(x, u), "large entries")
            high += 1
    check(sum(x**4 for x in z if x < u**3) <= 8*C*u**3, "layer cake")
    return low, high


def compare_laws():
    """Use nonproportional level weights. Check both cross-shape signs."""
    samples = [F(1), F(3, 2), F(3), F(5), F(10), F(20)]
    counts = 0
    for p, M in product((2, 3, 6), map(F, (2, 4, 8))):
        z = [1 - kernel(s, M, p) for s in samples]
        for L in (samples, [1/x for x in samples], [F(2)] * len(samples),
                  [F(i) for i in (5, 2, 3, 8, 1, 3)]):
            a = [kernel(s, M, p) * (i+1) for i, s in enumerate(samples)]
            a = [v/sum(a) for v in a]
            b = [v*l for v, l in zip(a, L)]
            mean_L = sum(b)
            b = [v/mean_L for v in b]
            mean = sum(x*w for x, w in zip(z, a))
            bias = sum(x*w for x, w in zip(z, b)) - mean
            cov = sum(w*(x-mean)*l for w, x, l in zip(a, z, L))
            check(bias == cov/mean_L, "change of probability")
            both = mass = absolute = 0
            for i, j in product(range(len(z)), repeat=2):
                wt = (a[i]*b[j]+a[j]*b[i])/2
                val = (z[i]-z[j])*(L[i]-L[j])/(L[i]+L[j])
                both += wt*val
                absolute += wt*abs(val)
                mass += wt
            check(both == bias and abs(bias) <= absolute <= mass == 1,
                  "symmetrized cross-ratio identity")
            for c in (F(2, 3), F(2), F(7, 4)):
                rescale = sum((j+1)*kernel(s, c*M, p) for j, s in enumerate(samples))
                base = sum((j+1)*kernel(s, M, p) for j, s in enumerate(samples))
                check(rescale/base == sum(w/(1+(c**p-1)*x) for x, w in zip(z, a)),
                      "Stieltjes transform")
            counts += 1
    print(f"PASS {counts} cross-ratio laws and {3*counts} rescaling identities")


def main():
    compare_laws()
    graph_count = thermal = fields = small = large = 0
    # Exact finite test fixtures. These graphs do not estimate a transition.
    for shape in ((1, 1, 1), (2, 1, 3), (1, 3, 2)):
        chis = []
        last = [F(1)] + [F(0)] * 7
        for k in range(9):
            bonds = [(a, a ^ (1 << i), F(9, 8)**(k*shape[i]))
                     for a in range(8) for i in range(3) if not (a >> i) & 1]
            row = rows(bonds)
            graph_count += 1
            check(all(x >= y for x, y in zip(row, last)), "GKS")
            chis.append(sum(row))
            ratios = []
            for j in range(1, 6):
                u = F(1, 2**j)
                r, z = field_score(row, u)
                if j == 1:
                    first = z
                ratios.append(r)
                a, b = loss(row, last, u)
                small += a
                large += b
                fields += 1
            check(prod(ratios)*first == field_score(row, F(1, 64))[1], "field product")
            last = row
        # Include a deliberately nonmonotone list of observables.
        for values in (chis, chis[::2] + list(reversed(chis[1::2]))):
            atoms = [(x, F(1, 2**i)) for i, x in enumerate(values)]
            for p in (2, 3, 5, 8):
                ratios = []
                for j in range(1, 6):
                    r, W = score(atoms, F(2**j), p)
                    if j == 1:
                        first = W
                    ratios.append(r)
                    thermal += 1
                check(prod(ratios)*first == score(atoms, F(64), p)[1], "thermal product")
    check(small*large > 0, "exercise both branches")
    print(f"PASS {graph_count} cube rows by two exact expansions")
    print(f"PASS {thermal} thermal and {fields} field scores with telescoping products")
    print(f"PASS {small} small and {large} large entry error tests")


if __name__ == "__main__":
    main()
