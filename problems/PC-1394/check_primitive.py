"""Finite open-chain checks of (U10)-(U13), (U17) and (V4).

Run with Python 3 and NumPy. No random numbers or input data are needed.
The dense swap uses the sign of a graded transposition on basis states.
The right sides use matrix units with the parity string on preceding sites.
Coefficients and probabilities are dyadic, and all checks are entrywise.
"""

from itertools import combinations, product
import os

for variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np


def verify(weights, length, epsilon, narrow):
    d = len(weights)
    size = d**length
    sites = range(length)
    bonds = range(length - 1)
    colors = range(d)
    pairs = list(combinations(sites, 2))
    sig = [epsilon, epsilon] + [-epsilon] * (d - 2)
    prob = np.asarray(weights, dtype=float) / sum(weights)
    p = prob[0]
    assert p == prob[1]
    eye = np.eye(size)
    errors = {}

    def check(label, left, right):
        error = float(np.max(np.abs(left - right)))
        assert error <= 1e-12, (label, error)
        errors[label] = max(error, errors.get(label, 0.0))

    def tensor(factors):
        result = 1.0
        for factor in factors:
            result = np.kron(result, factor)
        return result

    rho = tensor([prob] * length)

    # Explicit transposition of two arbitrary tensor slots, including crossings
    # with all intermediate colors. Basis indices are in lexicographic order.
    def swap(i, j):
        matrix = np.zeros((size, size))
        for col, word in enumerate(product(colors, repeat=length)):
            left = sig[word[i]] < 0
            right = sig[word[j]] < 0
            crossings = sum(sig[a] < 0 for a in word[i + 1:j])
            power = left * right + (left + right) * crossings
            out = list(word)
            out[i], out[j] = out[j], out[i]
            row = np.ravel_multi_index(tuple(out), (d,) * length)
            matrix[row, col] = (-1)**power
        return matrix

    P = {(i, j): swap(i, j) for i, j in pairs}
    H = sum(P[x, x + 1] for x in bonds)

    def D(matrix):
        return 1j * (H @ matrix - matrix @ H)

    E = np.zeros((length, d, d, size, size))
    for i, a, b in product(sites, colors, colors):
        unit = np.zeros((d, d))
        unit[a, b] = 1
        E[i, a, b] = tensor(
            unit if j == i else np.diag(sig)
            if j < i and sig[a] != sig[b] else np.eye(d)
            for j in sites
        )
    X = E.copy()
    for a in colors:
        X[:, a, a] -= prob[a] * eye
    J = np.zeros((length - 1, d, d, size, size), dtype=complex)
    for x, a, b in product(bonds, colors, colors):
        J[x, a, b] = 1j * (E[x, a, b] - E[x + 1, a, b]) @ P[x, x + 1]

    def Y(i, j, a, b):
        return 1j * (E[i, a, b] - E[j, a, b]) @ P[i, j]

    # No spatial periodicity. All triples include either endpoint as a possible
    # third slot. The kernel is symmetric and deliberately not translation invariant.
    def G(i, j, k):
        r, s, t = sorted((i, j, k))
        return (3 + 2*r + 3*s + t + r*s + s*t*t) / 8

    def weight(i, j, c):
        if not narrow or c < 2 or abs(i - j) == 1:
            return 1
        return 0.25

    A = E[:, 0, 1]
    B = E[:, 1, 0]
    spin = (E[:, 0, 0] - E[:, 1, 1]) / 2
    spin_current = (J[:, 0, 0] - J[:, 1, 1]) / 2
    T = np.zeros_like(eye, dtype=complex)
    T_distinct = T.copy()
    derivative = T.copy()
    Hprime = np.zeros(length)
    for i, j in pairs:
        w = weight(i, j, 2)
        spin_pair = 2j * epsilon * (spin[i] @ A[j] - A[i] @ spin[j])
        mixed = w * Y(i, j, 0, 1) + (1 - w) * spin_pair
        centered = sum(
            1j * sig[c] * weight(i, j, c)
            * (X[i, 0, c] @ X[j, c, 1] - X[j, 0, c] @ X[i, c, 1])
            for c in colors
        )
        check("U3", mixed, centered)
        Hprime[i] += G(i, j, j)
        Hprime[j] -= G(i, j, i)
        for k in sites:
            term = G(i, j, k) * mixed @ B[k]
            T += term
            if k not in (i, j):
                T_distinct += term
            if i + 1 == j:
                # T1 before reindexing so neither open endpoint is lost.
                derivative += 2 * G(i, j, k) * (A[i] - A[j]) @ B[k]
        for x in bonds:
            derivative += (G(i, j, x + 1) - G(i, j, x)) * centered @ J[x, 1, 0]

    subtraction = 2j * epsilon * p * sum(Hprime[x] * spin[x] for x in sites)
    remainder = T - subtraction
    check("U10", np.diag(remainder) @ rho, 0)
    for i, a, b in product(sites, colors, colors):
        # Tr(rho E^* remainder), testing every matrix unit at every site.
        check("U10", np.einsum("ij,ij,j->", E[i, a, b], remainder, rho), 0)

    def partial_trace(matrix, y):
        # The doublet term is even on each site. The extra terms have odd
        # parity at y, so their diagonal contraction vanishes.
        before = d**y
        after = d**(length - 1 - y)
        view = matrix.reshape(before, d, after, before, d, after)
        return np.einsum("aibcid,i->abcd", view, prob)

    contact = np.zeros_like(T)
    for x in bonds:
        for y in sites:
            if y in (x, x + 1):
                continue
            for c in colors:
                xi = 1j * sig[c] * (
                    J[x, 0, c] @ X[y, c, 1] - X[y, 0, c] @ J[x, c, 1]
                )
                for k in sites:
                    diff = (G(x + 1, y, k) * weight(x + 1, y, c)
                            - G(x, y, k) * weight(x, y, c))
                    term = np.sign(y - x) * diff * xi @ B[k]
                    derivative += term
                    if k == y:
                        contraction = partial_trace(term, y)
                        # Test the surviving diagonal current before summing c.
                        expected = (np.sign(y - x) * diff * 1j * epsilon * p
                                    * (J[x, 0, 0] if c == 0 else
                                       -J[x, 1, 1] if c == 1 else 0 * eye))
                        check("U13", contraction, partial_trace(expected, y))
                        contact += expected

    check("U12", D(T), derivative)
    expected_principal = 2j * epsilon * p * sum(
        (G(x + 1, x, x) + G(x, x + 1, x + 1)) * spin_current[x]
        for x in bonds
    )
    check("U13", contact - D(subtraction), expected_principal)
    # Neither the third-slot contacts nor the one-site subtraction are inert.
    assert np.max(np.abs(D(T_distinct) - derivative)) > 1e-3
    assert np.max(np.abs(contact - expected_principal)) > 1e-3

    # Centered odd pairs for both orientations of the transition. Check the
    # entire replacement before division by the nonzero 2i times z_b-z_a.
    for extra in range(2, d):
        for a, b in ((0, extra), (extra, 1)):
            delta = sig[b] * prob[b] - sig[a] * prob[a]
            odd = np.zeros_like(T)
            rhs = odd.copy()
            main = odd.copy()
            for i, j in pairs:
                F = (1 + i + j + 2*i*j) / 4
                centered = sum(
                    1j * sig[c] * (X[i, a, c] @ X[j, c, b]
                                    - X[j, a, c] @ X[i, c, b])
                    for c in colors
                )
                check("U2", Y(i, j, a, b),
                      centered + 1j * delta * (X[i, a, b] - X[j, a, b]))
                odd += F * centered
                if i + 1 == j:
                    rhs += 2 * F * (X[i, a, b] - X[j, a, b])
                    main += 2j * delta * F * J[i, a, b]
            for x in bonds:
                for y in sites:
                    if y in (x, x + 1):
                        continue
                    diff = (1 + 2*y) / 4
                    rhs += np.sign(y - x) * diff * sum(
                        1j * sig[c] * (J[x, a, c] @ X[y, c, b]
                                        - X[y, a, c] @ J[x, c, b])
                        for c in colors
                    )
            check("U17", D(odd), rhs + main)
            assert np.max(np.abs(D(odd) - rhs)) > 1e-3

    maxima = " ".join(f"{name}={error:.2g}" for name, error in errors.items())
    print(f"weights={weights} N={length} epsilon={epsilon:+d} narrow={narrow} {maxima}")


if __name__ == "__main__":
    for sign, use_narrow in product((1, -1), (False, True)):
        verify((3, 3, 10), 4, sign, use_narrow)
        verify((2, 2, 5, 7), 3, sign, use_narrow)
    print("All checks passed, including omission controls.")
