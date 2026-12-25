"""Small open-chain check of the boundary resistance variational identity.

Run python check_baths.py with Python 3, NumPy and SciPy. Pauli words,
including identities on individual sites, are orthonormal for normalized
trace. Matrix indices below use sites 0,...,N-1. The all-identity word
is removed throughout the linear solves. The exchange is one.
"""

from itertools import combinations, product

import numpy as np
from scipy import linalg, sparse
from scipy.sparse.linalg import spsolve


def bond_derivative():
    """Construct i[sum_a S^a tensor S^a, .] directly on two sites."""
    sigma = [np.eye(2), np.array([[0, 1], [1, 0]]),
             np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])]
    words = np.array([np.kron(a, b) for a in sigma for b in sigma])
    h = sum(np.kron(a, a) for a in sigma[1:]) / 4
    image = 1j * (h @ words - words @ h)
    d = words.reshape(16, 16).conj() @ image.reshape(16, 16).T / 4
    assert not np.any(d.imag)
    assert np.array_equal(d, -d.T)
    return sparse.csr_matrix(d.real)


def chain(n):
    """Build the full traceless generator with open boundaries."""
    bond = bond_derivative()
    d = sparse.csr_matrix((4**n, 4**n))
    for x in range(n-1):
        left, right = sparse.eye(4**x), sparse.eye(4**(n-x-2))
        d += sparse.kron(sparse.kron(left, bond), right, format="csr")
    d = d[1:, 1:]
    labels = np.array(list(product(range(4), repeat=n)))[1:]
    g = np.count_nonzero(labels[:, [0, -1]], axis=1)
    even = np.count_nonzero(labels, axis=1) % 2 == 0
    assert d[even][:, even].nnz == d[~even][:, ~even].nnz == 0

    def word(*letters):
        index = sum(k * 4**(n-1-x) for x, k in letters)
        result = np.zeros(4**n-1)
        result[index-1] = 1
        return result

    def cross(x, y):
        return (word((x, 1), (y, 2)) - word((x, 2), (y, 1))) / 4

    drive = (word((0, 3)) - word((n-1, 3))) / 2
    return d, g, even, drive, cross


def trial(y, d, g, drive, current):
    """Return the two unscaled terms A and C after checking feasibility."""
    residual = d @ y - 4 * drive
    assert current @ y == 1
    assert not np.any(residual[g == 0])
    hit = g > 0
    return (y @ (g * y), np.sum(residual[hit]**2 / g[hit]))


def check(n):
    d, g, even, drive, cross = chain(n)
    bonds = [cross(i, i+1) for i in range(n-1)]
    current = bonds[0]
    y0 = 8 * sum(cross(i, j) for i, j in combinations(range(n), 2))
    a0, c0 = trial(y0, d, g, drive, current)
    assert (a0, c0) == (16*(n-1), 0)
    print(f"N={n}   A0={a0:g}  C0={c0:g}", end="")
    if n >= 3:
        inner = sum(cross(i, j) for i, j in combinations(range(1, n-1), 2))
        yinf = 8 * (bonds[0] + bonds[-1] + inner)
        ainf, cinf = trial(yinf, d, g, drive, current)
        assert ainf == 16
        assert cinf == (2 if n == 3 else 8*(n-3))
        print(f"  Ainf={ainf:g}  Cinf={cinf:g}", end="")
    print()

    # Compute the affine feasible set without using either trial vector.
    # D sends even words to odd words, so interior odd rows suffice.
    de = d[:, even]
    interior = (~even) & (g == 0)
    rows = np.vstack([current[even], de[interior].toarray()])
    rhs = np.zeros(len(rows))
    rhs[0] = 1
    base = linalg.lstsq(rows, rhs)[0]
    free = linalg.null_space(rows)

    # Only odd output rows can occur in DY - 4 drive.
    hit = (~even) & (g > 0)
    first = np.diag(np.sqrt(g[even]))
    second = de[hit].toarray() / np.sqrt(g[hit, None])
    goal = 4 * drive[hit] / np.sqrt(g[hit])
    for rate in (0.25, 1.0, 4.0):
        # Direct solution uses all traceless words and no parity reduction.
        generator = d + sparse.diags(rate * g)
        state = spsolve(generator.tocsc(), rate * drive)
        np.testing.assert_allclose(generator @ state, rate * drive, atol=2e-12)
        j = current @ state
        assert j > 0
        np.testing.assert_allclose(np.array(bonds) @ state, j, atol=2e-12)

        # Constrained least squares in the null space of the equality rows.
        design = np.vstack([first, second / rate])
        target = np.concatenate([np.zeros(first.shape[0]), goal / rate])
        coeff = linalg.lstsq(design @ free, target - design @ base)[0]
        y = base + free @ coeff
        np.testing.assert_allclose(rows @ y, rhs, atol=2e-11)
        residual = design @ y - target
        minimum = residual @ residual
        resistance = 8 / rate + rate * minimum
        np.testing.assert_allclose(2 / j, resistance, rtol=2e-11, atol=2e-11)
        assert minimum <= a0 + 2e-10
        if n >= 3:
            assert minimum <= ainf + cinf / rate**2 + 2e-10
        print(f"  Gamma={rate:4g}  j={j:.11f}  2/j={2/j:.10f}"
              f"  variational={resistance:.10f}  abs_error={abs(2/j-resistance):.2e}")


if __name__ == "__main__":
    for size in range(2, 6):
        check(size)
