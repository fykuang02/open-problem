"""Finite checks for the one-hole barrier bound. Run with python -I check.py."""
from collections import Counter
from itertools import product
from math import prod

import numpy as np


def bond_sum(a, b, x):
    # Spins are twice S^z. Inserting zero suppresses each missing bond.
    upper = a[:x] + (0,) + a[x:]
    return (sum(u * v for u, v in zip(upper, b))
            + sum(u * v for leg in (upper, b) for u, v in zip(leg, leg[1:])))


def enumerate_ladder(n):
    counts = Counter()
    for slots in product((-1, 1), repeat=2 * n + 1):
        a, b = slots[:n], slots[n:]
        steps = tuple(a[i] * (b[i] - b[i + 1]) // 2 for i in range(n))
        counts[steps] += 1
        for x in range(1, n):
            actual = bond_sum(a, b, x) - bond_sum(a, b, 0)
            assert actual == 2 * sum(steps[:x]) - a[x - 1] * a[x]
    for word in product((-1, 0, 1), repeat=n):
        assert counts[word] == 2 * prod(2 if z == 0 else 1 for z in word)
    print("bond sums and joint step law:", sum(counts.values()), "states,",
          len(counts), "words")


def barrier():
    m = 4
    r = 18 * m + 1
    # A physical spin word. The first and last m sites are flat in W,
    # with eight positive steps in the middle segment of length 16m.
    a, b = [], [1]
    for i in range(1, r + 2):
        a.append(b[-1])
        b.append(-b[-1] if m < i <= m + 8 else b[-1])
    a, b = tuple(a), tuple(b)
    raw = np.array([bond_sum(a, b, x) - bond_sum(a, b, 0)
                    for x in range(r + 1)])
    intervals = (m, r - 1)
    totals = Counter()
    for j in (5, 16):
        v = (j / 4) * raw
        gap = min(v[r-m:r]) - max(v[1:m+1])
        d = gap / 2
        assert d >= 4 and d >= j * m**0.5 / 8
        matrix = np.diag(v) - np.eye(r + 1, k=1) - np.eye(r + 1, k=-1)
        for energy in np.linspace(-j, 5 * j, 31):
            end = max(intervals, key=lambda k: min(abs(v[k-m+1:k+1] - energy)))
            assert min(abs(v[end-m+1:end+1] - energy)) >= d
            for eta in (0.125, 1.0):
                totals[(j, end)] += 1
                mat = matrix - (energy + 1j * eta) * np.eye(r + 1)
                rhs = np.eye(r + 1)[:, [0, end + 1]]
                full = np.linalg.solve(mat, rhs)
                left = np.linalg.solve(mat[:end+1, :end+1], rhs[:end+1, 0])
                assert abs(left[-1]) <= (2 / d)**m / eta
                assert abs(full[-1, 0]) > 0
                assert abs(1 - full[-1, 1] * left[-1] / full[-1, 0]) < 1e-9
        assert all(totals[j, k] for k in intervals)
        print(f"j={j}, measured gap={gap:g}, resolvent checks:",
              sum(totals[j, k] for k in intervals), "both barriers used")


if __name__ == "__main__":
    enumerate_ladder(6)
    barrier()
    print("PASS")
