"""Finite checks for law.md. Run with Python 3, NumPy, SciPy and SymPy.

    python check_law.py

The first test uses exact rational matrices at distinct real parameters.
The second test independently builds the periodic and equally spaced
matrices in the spin bit basis. These are finite checks of the identities.
They do not test convergence of the infinite-volume dynamics.
"""

import numpy as np
import scipy.sparse as sparse
import sympy as sp


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def exact_test(n_sites):
    n = n_sites
    size = 2**n
    half = sp.Rational(1, 2)
    zero = sp.zeros(size)
    plus = []
    for site in range(n):
        mask = 1 << site
        plus.append(sp.SparseMatrix(size, size, {
            (state + mask, state): 1
            for state in range(size) if not (state & mask)
        }))
    minus = [op.T for op in plus]
    sx = [(p + m) / 2 for p, m in zip(plus, minus)]
    sy = [(p - m) / (2 * sp.I) for p, m in zip(plus, minus)]
    sz = [(p * m - m * p) / 2 for p, m in zip(plus, minus)]
    total_plus = sum(plus, zero)
    total_minus = sum(minus, zero)
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    ordered = [(i, j) for i in range(n) for j in range(n) if i != j]
    dot = {(i, j): sum((s[i] * s[j] for s in (sx, sy, sz)), zero)
           for i, j in pairs}
    cross = {(i, j): sx[i] * sy[j] - sy[i] * sx[j] for i, j in pairs}

    def ad(x, y):
        return x * y - y * x

    for i, j in pairs:
        h, c = dot[i, j], cross[i, j]
        require(sp.I * ad(h, sz[i]) == -c, "one-spin sign")
        require(sp.I * ad(h, c) == half * (sz[i] - sz[j]), "same-bond factor")

    z = list(map(sp.Integer, (2, 5, 11, 19, 43)[:n]))
    w = {(i, j): (z[i] + z[j]) / (z[i] - z[j]) for i, j in ordered}
    g = {ij: wij**2 - 1 for ij, wij in w.items()}

    def half_rows(entries):
        return [half * sum(entries[i, j] for j in range(n) if j != i)
                for i in range(n)]

    p = half_rows(w)
    dz = [pi * zi for pi, zi in zip(p, z)]
    dw = {}
    for i, j in ordered:
        dw[i, j] = ((dz[i] + dz[j]) - w[i, j] * (dz[i] - dz[j])) / (z[i] - z[j])
        require(dw[i, j] == -half * g[i, j] * (p[i] - p[j]), "L2 derivative of W")
    dp = half_rows(dw)
    for i in range(n):
        expected = -sum(g[i, j] * w[i, j] for j in range(n) if j != i) / 4
        require(dp[i] == expected, "L2 derivative of p")
    for i, j in pairs:
        for k in range(j + 1, n):
            a = g[i, j] * (w[j, k] - w[i, k])
            b = g[j, k] * (w[i, j] - w[i, k])
            c = g[i, k] * (w[i, j] + w[j, k])
            require(a == b == c, "three-site coefficients")

    def make_q(fields, weights):
        single = sum((fields[i] * sz[i] for i in range(n)), zero)
        bilocal = sum((weights[ij] * cross[ij] for ij in pairs), zero)
        return single + sp.I * bilocal

    generator = sum((g[ij] * dot[ij] for ij in pairs), zero)
    q = make_q(p, w)
    dq = make_q(dp, dw)
    require(2 * dq + ad(generator, q) == zero, "full L3 equation")
    require(ad(generator, total_plus) == zero, "total spin")
    q_origin = make_q([i - half * (n - 1) for i in range(n)], {ij: -1 for ij in pairs})

    def mixed_trace(a):
        return (a * a * total_plus * total_minus * a * a * total_minus * total_plus).trace()

    def moments(a):
        x = total_plus
        values = []
        for degree in range(7):
            values.append(2 * (total_minus * x).trace() / (size * n))
            x = ad(a, x)
        return values

    require(mixed_trace(q) == mixed_trace(q_origin), "mixed word trace")
    if n >= 4:
        require(mixed_trace(q) != 0, "nonzero mixed trace")
    values = moments(q)
    require(values == moments(q_origin), "exact ad moments")
    require(values[2] == sp.Rational((n - 1) * (n - 2), 12), "exact second moment")
    print(f"  N={n}  passed  unscaled moments 0..6 = {values}")


def numerical_ring_test(n):
    size = 2**n
    states = np.arange(size)
    spin = np.array([((states >> j) & 1) - 0.5 for j in range(n)])
    ring = np.zeros((size, size), dtype=complex)
    raising = np.zeros_like(ring)
    velocities = (np.arange(n) - (n - 1) / 2) * np.pi / n
    fields = np.diag(velocities @ spin).astype(complex)
    for i in range(n):
        down = states[spin[i] < 0]
        raising[down + (1 << i), down] = 1
        for j in range(i + 1, n):
            src = down[spin[j, down] > 0]
            dst = src + (1 << i) - (1 << j)
            coefficient = 0.5j * np.pi / n / np.tan(np.pi * (j - i) / n)
            ring[dst, src] += coefficient
            ring[src, dst] -= coefficient
            fields[dst, src] += np.pi / (2 * n)
            fields[src, dst] -= np.pi / (2 * n)

    def moments(matrix):
        a = sparse.csr_matrix(matrix)
        x = raising.copy()
        values = []
        for degree in range(11):
            values.append(2 * np.sum(raising * x) / (size * n))
            x = a @ x - (a.T @ x.T).T
        return np.array(values)

    m_ring, m_fields = moments(ring), moments(fields)
    error = np.max(np.abs(m_ring - m_fields))
    # The finite variance follows from sum cot^2(pi*r/N) = (N-1)(N-2)/3.
    variance = (np.pi / n)**2 * (n - 1) * (n - 2) / 12
    require(error < 1e-10, "periodic moments")
    require(abs(m_ring[2] - variance) < 1e-12, "periodic variance")
    print(f"  N={n}  max |difference| = {error:.3e}  variance = {m_ring[2].real:.10f}")


if __name__ == "__main__":
    print("Exact bond, L2, triple, L3 and word-trace checks at rational parameters")
    for n_sites in range(2, 6):
        exact_test(n_sites)
    print("Periodic versus equally spaced plus bilocal, normalized moments 0..10")
    for n_sites in range(2, 10):
        numerical_ring_test(n_sites)
    print("All finite checks passed.")
