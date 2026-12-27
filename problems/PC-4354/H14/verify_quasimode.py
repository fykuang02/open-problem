"""Exact finite checks for QUASIMODE.md, Python 3.10+, no dependencies.

The local singlet and hopping norms are checked in verify_local.py.
No exact many-body spectrum or infinite-volume value is used or certified.
"""
from fractions import Fraction as Q
from itertools import product
from math import comb


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def incidences(length):
    # Test every displacement separately, so nonnegative averaging and
    # phase factors of absolute value one preserve the same upper bounds.
    sites = list(product(range(length), repeat=2))
    shifts = [(1, 0), (-1, 0), (0, 1), (0, -1)]

    def add(x, r):
        return ((x[0] + r[0]) % length, (x[1] + r[1]) % length)

    maxima = [0, 0]
    for r in sites:
        bond = dict.fromkeys(sites, 0)
        charge = dict.fromkeys(sites, 0)
        for x in sites:
            y = add(x, r)
            for z in {x, y}:
                charge[z] += 4  # norm bound for n_x n_y
            for e, f in product(shifts, repeat=2):
                for z in {x, add(x, e), y, add(y, f)}:
                    bond[z] += 1  # multiply through by 16*V
        require(len(set(bond.values())) == len(set(charge.values())) == 1,
                "translation-invariant load")
        maxima[0] = max(maxima[0], max(bond.values()))
        maxima[1] = max(maxima[1], max(charge.values()))
    require(maxima == [16 * 4, 8], "site load numerators")
    print("PASS site loads for all", len(sites), "displacements at L =",
          length, "pair 4/V charge 8/V")


def constants():
    # Norm sums divided by V for onsite and undirected hopping terms.
    h = {1: 4, 2: 2 * 2}

    def numerator(u, s, b):
        first = 2 * u * b
        second = 2 * (s + u - 1) * b
        return h[u] * first * second

    onsite = numerator(1, 4, 4)
    hopping = numerator(2, 4, 4)
    pair = onsite + hopping
    charge = numerator(2, 2, 8)  # onsite part commutes with every n_x n_y
    require((onsite, hopping, pair, charge) == (1024, 2560, 3584, 6144),
            "double commutator")
    print("PASS double commutator pair", onsite, "+", hopping, "=", pair,
          "charge", charge)
    return pair, charge


def filter_integrals(bounds):
    # Powers of s in (1-s^2), with the squared prefactor kept separate.
    base = (1, 0, -1)
    derivative = tuple(i * base[i] for i in range(1, len(base)))
    c = Q(15, 16)

    def norm2(poly):
        return c * sum(a * b * Q(1 - (-1)**(i + j + 1), i + j + 1)
                       for i, a in enumerate(poly) for j, b in enumerate(poly))

    require(sum(base) == sum(a * (-1)**i for i, a in enumerate(base)) == 0,
            "filter endpoints")
    require(norm2(base) == 1 and norm2(derivative) == Q(5, 2),
            "filter norms")

    # For 0 <= t <= 2 integrate f(s) f(s+t) over [-1, 1-t] as a
    # polynomial in t. The coefficients below are exact fractions.
    poly = [Q(0) for _ in range(6)]
    for i, a in enumerate(base):
        for j, b in enumerate(base):
            for k in range(j + 1):  # t^k from (s+t)^j
                d = i + j - k + 1
                factor = c * a * b * comb(j, k) / d
                for r in range(d + 1):
                    poly[k + r] += factor * comb(d, r) * (-1)**r
                poly[k] -= factor * (-1)**d
    require([32 * a for a in poly] == [32, 0, -40, 20, 0, -1],
            "autocorrelation polynomial")
    require(sum(a * 2**i for i, a in enumerate(poly)) == 0,
            "autocorrelation endpoint")
    require(-2 * poly[2] == norm2(derivative), "curvature at zero")
    costs = [2 * k * norm2(derivative) for k in bounds]
    require(costs == [17920, 30720], "squared disturbance coefficients")
    print("PASS filter norms squared 1 5/2, autocorrelation times 32",
          *(int(32 * a) for a in poly))
    print("PASS squared filtering constants", *(int(v) for v in costs))


if __name__ == "__main__":
    incidences(6)
    filter_integrals(constants())
