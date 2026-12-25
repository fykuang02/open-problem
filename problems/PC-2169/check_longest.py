"""Run with Python 3, NumPy and SciPy using python check_longest.py.

Direct diagonalization checks the finite rings in longest.md.
All comparisons use J=1 and the full normalized spin trace.
"""

from math import comb

import numpy as np
from scipy.linalg import expm


def ring(n):
    dim = 1 << n
    states = np.arange(dim)
    spin = np.array([((states >> i) & 1) - 0.5 for i in range(n)])
    ham = np.zeros((dim, dim))
    qop = np.zeros_like(ham, dtype=complex)
    exchange = np.zeros_like(ham)
    for i in range(n):
        for j in range(i + 1, n):
            angle = np.pi * (j - i) / n
            h = np.sin(angle)**-2
            ham[states, states] += h * spin[i] * spin[j]
            src = states[(spin[i] < 0) & (spin[j] > 0)]
            dst = src + (1 << i) - (1 << j)
            for a, b in ((dst, src), (src, dst)):
                ham[a, b] += h / 2
                exchange[a, b] += 1
            qop[dst, src] += 0.5j / np.tan(angle)
            qop[src, dst] -= 0.5j / np.tan(angle)
    q = 2 * np.pi / n
    sites = np.arange(1, n + 1)
    phase = np.exp(-1j * q * (sites @ spin))
    # G in (B2) has the opposite sign from the unscaled physical matrix.
    twisted = -(phase.conj()[:, None] * ham) * phase[None, :]
    b2_error = np.max(np.abs(twisted + ham - 2 * qop - exchange))
    comm_error = np.max(np.abs(ham @ qop - qop @ ham))
    energies, vectors = np.linalg.eigh(ham)
    times = np.array([0.0, 0.073, 0.91, 1.75, 3.04, 5.9, 11.47])
    # All times in the diagonalization are y=(pi/N)^2 t.
    differences = energies[:, None] - energies[None, :]

    def correlation(m):
        sz_mode = (np.exp(-1j * q * m * sites) @ spin) / np.sqrt(n)
        matrix = vectors.T @ (sz_mode[:, None] * vectors)
        weight = np.abs(matrix)**2 / dim
        return np.array([np.sum(weight * np.exp(1j * t * differences)) for t in times])

    field = sites - (n + 1) / 2
    formula = np.cos(2 * np.outer(times, field)).mean(axis=1) / 4
    b1_error = max(np.max(np.abs(correlation(m) - formula)) for m in (1, -1))
    x = np.zeros((dim, dim), dtype=complex)
    uniform = np.zeros((dim, dim))
    triangular = np.diag(field @ spin)
    for i in range(n):
        src = states[spin[i] < 0]
        x[src + (1 << i), src] = np.exp(-1j * q * sites[i]) / np.sqrt(n)
        uniform[src + (1 << i), src] = 1 / np.sqrt(n)
        for j in range(i + 1, n):
            moving = src[spin[j, src] > 0]
            triangular[moving + (1 << i) - (1 << j), moving] = 1
    sample = 0.91
    evolution = expm(-2j * sample * triangular)
    power = np.eye(dim)
    plain_power = np.eye(dim)
    phase_matrix = np.exp(1j * sample * differences)
    b4a_error = 0.0
    for degree in range(1, n + 1):
        power = (x @ power) / degree
        plain_power = (uniform @ plain_power) / degree
        value = np.sum(np.abs(vectors.T @ power @ vectors)**2 * phase_matrix) / dim
        triangular_value = np.sum(plain_power * (evolution @ plain_power @ evolution.conj())) / dim
        equal_time = comb(n, degree) / (2 * n)**degree
        b4a_error = max(b4a_error, abs(value - triangular_value) / equal_time)
        if n == 3 and degree == 2:
            if abs(value / equal_time - np.cos(2 * sample)) > 1e-12:
                raise AssertionError("N=3 two-raising example")
    print(f"N={n}  B1 {b1_error:.3e}  B2 {b2_error:.3e}  B4a {b4a_error:.3e}  commutator {comm_error:.3e}")
    if max(b1_error, b2_error, b4a_error, comm_error) >= 1e-10:
        raise AssertionError("finite-ring identities")
    if n == 4:
        actual = 4 * correlation(2)
        exact = 1/4 + np.cos(2 * times)/3 + 5*np.cos(4 * times)/12
        guess = (1 + np.cos(4 * times))/2
        if np.max(np.abs(actual - exact)) > 1e-12 or np.max(np.abs(actual - guess)) < 0.1:
            raise AssertionError("second harmonic")
        print("     m=2 exact expression verified, periodic finite-difference guess excluded")


if __name__ == "__main__":
    print("Maximum absolute discrepancies at the sampled times or over the full matrix")
    print("B4a errors use equal-time normalization for all degrees at y=0.91")
    for n_sites in range(2, 9):
        ring(n_sites)
    print("All finite checks passed. No asymptotic claim is tested.")
