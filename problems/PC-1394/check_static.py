"""Enumerate the local weighted traces for the spin and ballistic tests.

Run with Python 3 and NumPy via `python check_static.py`. Output contains no
finite-time extrapolation. Every contributing displacement is included. The
longest product needed has seven sites. Sites are in ordinary tensor order
with the grading sign built into each adjacent permutation.
"""

from itertools import product
from math import cos, pi
import numpy as np


class Inputs:
    """Action of local operators on every basis column of an open interval."""

    def __init__(self, weights, parity, length):
        dim = len(weights)
        self.index = np.arange(dim**length)
        self.colors = np.array(list(product(range(dim), repeat=length))).T
        self.prob = np.prod(weights[self.colors], axis=0)
        self.swaps = []
        for i in range(length - 1):
            a, b = self.colors[i], self.colors[i+1]
            sign = 1 - 2 * parity[a] * parity[b]
            dest = self.index + (b - a) * (dim - 1) * dim**(length - i - 2)
            self.swaps.append((dest, sign))

    def permute(self, i, column):
        dest, sign = self.swaps[i]
        label, coeff = column
        return dest[label], coeff * sign[label]

    def current(self, i, column, d):
        # Divide the current by i*g and use [P_i, d_{i+1}].
        j, coeff = column
        out, value = self.permute(i, column)
        right = self.colors[i+1]
        return out, value * (d[right[j]] - d[right[out]])

    def double_commutator(self, i, d):
        # All terms in [sum_j P_j,[P_i,d_{i+1}]].
        terms = []
        for j in (i-1, i, i+1):
            terms.append(self.permute(j, self.current(i, (self.index, 1), d)))
            terms.append(self.current(i, self.permute(j, (self.index, -1)), d))
        return terms

    def q3(self, i):
        # q_i/i = [P_i, P_{i+1}], removing the same i as in the current.
        return [self.permute(i, self.permute(i+1, (self.index, 1))),
                self.permute(i+1, self.permute(i, (self.index, -1)))]

    def pair(self, a, b):
        # Direct product-state inner product, including coincident outputs.
        value = 0.
        for ia, va in a:
            for ib, vb in b:
                value += np.sum(self.prob * va * vb * (ia == ib))
        return value


def correlations(data, d):
    # Current and its commutator. Disjoint terms have zero overlap by centering.
    r0, r2 = [], []
    for r in range(4):
        block = data[4+r]
        r0.append(block.pair([block.current(1, (block.index, 1), d)],
                             [block.current(1+r, (block.index, 1), d)]))
        r2.append(block.pair(block.double_commutator(1, d),
                             block.double_commutator(1+r, d)))
    return r0, r2


def transform(values, k):
    # All coefficients in these autocorrelations are real.
    return values[0] + 2 * sum(x*cos(k*r) for r, x in enumerate(values[1:], 1))


def projection(block, d):
    # Seven sites with the current at (2,3). Triple starts 0,1,2,3
    # exhaust all overlapping positions. Include the disjoint start 4 too.
    j = [block.current(2, (block.index, 1), d)]
    return sum(block.pair(j, block.q3(i)) for i in range(5))


def check_model(title, weights, parity):
    weights, parity = np.asarray(weights), np.asarray(parity)
    if not np.isclose(weights.sum(), 1.) or np.min(weights) <= 0:
        raise ValueError("expected positive normalized probabilities")
    data = {m: Inputs(weights, parity, m) for m in range(4, 8)}
    spin = np.zeros(len(weights))
    spin[:2] = (.5, -.5)
    count = 4 * spin**2
    z = (1 - 2*parity) * weights
    b, c = weights @ z, weights @ (z**2)
    errors = []
    print(title, "weights", tuple(weights.tolist()))
    if weights[0] == weights[1]:
        p = weights[0]
        chi = p / 2.
        A = np.sum(weights[2:] * (p + weights[2:])**2)
        r0, r2 = correlations(data, spin)
        print("  A = %.10f" % A)
        for k in (0., .732, 1.831, pi):
            delta = 2 - 2*cos(k)
            m0, m2 = transform(r0, k)/chi, transform(r2, k)/chi
            prediction = 4*(1-A) + 6*delta
            errors.extend((abs(m0-2), abs(m2-prediction)))
            print("  k = %.6f   current moments / chi = %.10f  %.10f"
                  "   predicted second = %.10f" % (k, m0, m2, prediction))

    block = data[7]
    qnorm = transform([block.pair(block.q3(0), block.q3(r))
                       for r in range(4)], 0.)
    expected_norm = 2*(1+c-2*b*b)
    errors.append(abs(qnorm-expected_norm))
    print("  Q3 norm squared = %.10f   predicted %.10f" % (qnorm, expected_norm))
    for label, d in (("spin", spin), ("doublet", count)):
        measured = projection(block, d)
        predicted = 4*(weights @ (d*z) - (weights @ d)*b)
        errors.append(abs(measured-predicted))
        print("  %-7s current overlap = % .10f   predicted % .10f"
              % (label, measured, predicted))
    if max(errors) > 1e-11:
        raise ArithmeticError((title, max(errors)))
    print("  All absolute errors below 1e-11.")


if __name__ == "__main__":
    print("Local traces at g = 1. The first two colors form the doublet.")
    check_model("t-J", [.2, .2, .6], [1, 1, 0])
    check_model("EKS", [.125, .125, .5, .25], [0, 0, 1, 1])
    check_model("t-J biased", [.33, .19, .48], [1, 1, 0])
    check_model("EKS biased", [.12, .27, .48, .13], [0, 0, 1, 1])
