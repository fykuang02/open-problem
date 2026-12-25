"""Finite-dimensional checks of the contact moments.

Run python check_moments.py with NumPy, SciPy and check_baths.py present.
The operator identities use exact dyadic coefficients. Only sizes 2 to
5 use a dense quotient diagonalization. All site indices in code start
at zero and Pauli letters 0, 1, 2 denote the x, y, z axes.
"""

from itertools import combinations, product

import numpy as np
from scipy import linalg

from check_baths import chain


def spectrum(d, g, even, current, y0):
    # Find the full homogeneous constraint space, independently of the
    # explicit representatives in the proof.
    interior = (g == 0) & ~even
    rows = np.vstack([current[even], d[interior][:, even].toarray()])
    kernel = linalg.null_space(rows)
    a = np.sqrt(g[even, None]) * kernel
    k = (d[:, even] @ kernel) / np.sqrt(np.maximum(1, g[:, None]))
    np.testing.assert_allclose(k[g == 0], 0, atol=1e-11)

    # Coordinates with unit endpoint metric, plus metric-null directions.
    _, sv, vh = linalg.svd(a, full_matrices=False)
    mask = sv > 1e-9
    positive, null = vh[mask].T / sv[mask], vh[~mask].T
    # Eliminate the metric-null directions by minimizing the derivative cost.
    if null.shape[1]:
        positive -= null @ linalg.lstsq(k @ null, k @ positive)[0]
    image = k @ positive
    values, eigvec = linalg.eigh(image.T @ image)
    overlaps = eigvec.T @ ((kernel @ positive).T @ ((g * y0)[even]))
    assert np.min(values) > -1e-10
    pos = values > 1e-9
    assert np.linalg.norm(overlaps[~pos]) < 1e-9
    return np.array([overlaps[pos]**2 @ (values[pos]**p)
                     for p in (-2, -1, 0, 1, 2)])


def check(n):
    d, g, even, drive, cross = chain(n)
    start = np.zeros_like(drive)

    def word(sites, letters):
        return sum((c+1)*4**(n-1-i) for i, c in zip(sites, letters)) - 1

    def operators(sites):
        # The common Pauli basis on the original N sites is used even
        # for observables confined to the inner interval.
        q8 = start.copy()
        a3 = start.copy()
        z1 = start.copy()
        for i, j in combinations(sites, 2):
            q8 += 8*cross(i, j)
            z1 -= 64*(j-i-1)*cross(i, j)
        for triple in combinations(sites, 3):
            for b in range(3):
                a3[word(triple, (b, b, 2))] += 4
                a3[word(triple, (2, b, b))] -= 4
        for quad in combinations(sites, 4):
            for b in range(3):
                for p, q, weight in [(0, 1, -8), (1, 0, 8)]:
                    for labels in [(p, b, q, b), (p, b, b, q), (b, p, b, q)]:
                        z1[word(quad, labels)] += weight
        a1 = a3.copy()
        for t, i in enumerate(sites):
            a1[word([i], [2])] += 4*(2*t-len(sites)+1)
        u = start.copy()
        if len(sites) >= 3:
            yinf = 8*(cross(sites[0], sites[1]) + cross(sites[-2], sites[-1]))
            for i, j in combinations(sites[1:-1], 2):
                yinf += 8*cross(i, j)
            u = yinf - q8
        return q8, a1, a3, z1, u

    y0, a1, a3, z1, u = operators(range(n))
    assert np.array_equal(d @ y0, 4*drive)
    assert np.array_equal(d @ a1, g*y0)
    assert np.array_equal(d @ z1, g*a3)
    second_upper = 128*(n-1)*(n-2)*(7*n-17)
    first_inverse = 64*(n-1)*(n-2)
    first = 8*(n-3) if n >= 4 else (2 if n == 3 else 0)
    second = 8*(n-3)**2-4*(n-3)+2 if n >= 5 else [0, 0, 0, 0.25, 6.5][n]
    assert (g*z1) @ z1 == second_upper
    assert (g*a3) @ a3 == first_inverse
    du = d @ u
    den = np.maximum(g, 1)
    assert not np.any(du[g == 0])
    assert du @ (du / den) == first
    if n <= 5:
        actual = spectrum(d, g, even, cross(0, 1), y0)
        target = [second_upper, first_inverse, 16*(n-2), first, second]
        # In these small examples even the upper bound for m_-2 is attained.
        np.testing.assert_allclose(actual, target, rtol=1e-10, atol=1e-10)
        print(f"N={n} quotient m[-2..2]={np.round(actual, 7).tolist()}")

    if n < 4:
        return
    _, a1_int, _, z1_int, u_int = operators(range(1, n-1))
    w = 0.5*a1_int
    w[word([1], [2])] += 1
    w[word([n-2], [2])] -= 1
    hb = d @ (du + w)
    assert not np.any(hb[g == 0])
    rep = -hb / den
    for x in [0, n-2]:
        current = cross(x, x+1)
        rep -= 8*(rep @ current)*current
    assert rep @ (g*rep) == second
    correction = start.copy()
    if n >= 5:
        correction = -z1_int/4 + u_int/4 - 2*cross(1, n-2)
    assert not np.any((d @ (rep + correction))[g == 0])

    # Independent list of every coefficient used in the second-moment norm.
    listed = start.copy()
    for k in range(2, n-1):
        listed -= 4*(cross(0, k) + cross(n-1-k, n-1))
    axes = np.eye(3)
    gram = np.zeros((3, 3))
    for labels in product(range(3), repeat=4):
        a, b, c, e = axes[list(labels)]
        left = np.cross(a, b)
        right = np.cross(c, e)
        m = 2*(e*(left @ c) - left*(c @ e))
        ell = np.cross(np.cross(np.cross(b, c), a), e)
        p = np.cross(left, right) + a*(b @ right) - right*(a @ b)
        vec = np.array([m[2], ell[2], p[2]]) / 2
        gram += np.outer(vec, vec)
        if n == 4:
            val = a*(b @ right) - right*(a @ b) + m/2
            listed[word([0, 1, 2, 3], labels)] -= val[2]/4
            continue
        listed[word([0, 1, n-2, n-1], labels)] += np.cross(left, right)[2]/2
        for j, k in combinations(range(2, n-1), 2):
            val = (m + (j == 2)*ell + (j == 2 and k == 3)*p)[2]/2
            listed[word([0, 1, j, k], labels)] -= val
            listed[word([n-1, n-2, n-1-j, n-1-k], labels)] += val
    assert np.array_equal(gram, [[8, -1, -1], [-1, 2, -0.5], [-1, -0.5, 2]])
    assert np.array_equal(listed, rep)
    print(f"N={n} representative m[2]={second:g}  exact residual=0")


if __name__ == "__main__":
    for size in range(2, 9):
        check(size)
