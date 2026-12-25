"""Exhaustive integer checks of (F2), the AP signs and the run expansion.

Python 3.10 or newer. Each perfect matching is generated once. The
polynomial variable z marks a flippable plaquette selected in expanding
(1+z)^A. Keep every coefficient. Exponents of i are stored modulo four.
"""

from collections import Counter
from functools import lru_cache
from math import comb

if not __debug__:
    raise RuntimeError("Enable assertions.")


def convolve(x, y):
    out = [0] * (len(x) + len(y) - 1)
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            out[i + j] += a * b
    return tuple(out)


@lru_cache(None)
def stack(n, occupied):
    # Each bit is a present dimer. Consecutive occupied bits, including
    # the closing pair, support a selected run. Enumerate non-overlapping
    # intervals of length r+1 for r marks, plus the all-marks cycle.
    intervals = []
    full = (1 << n) - 1
    for i in range(n):
        mask = 1 << i
        for r in range(1, n):
            mask |= 1 << ((i + r) % n)
            if mask & ~occupied:
                break
            intervals.append((mask, r))
    counts = Counter()

    def choose(start, free, marks):
        counts[marks] += 1
        for j in range(start, len(intervals)):
            mask, degree = intervals[j]
            if not mask & ~free:
                choose(j + 1, free ^ mask, marks + degree)

    choose(0, occupied, 0)
    if occupied == full:
        counts[n] += 1
    return tuple(counts[k] for k in range(max(counts) + 1))


def check(L, M):
    N = L * M
    neighbors = [[] for _ in range(N)]
    faces = []
    for y in range(M):
        for x in range(L):
            p = L * y + x
            right = L * y + (x + 1) % L
            up = L * ((y + 1) % M) + x
            # horizontal stack x, vertical stack L+y
            for q, i, bit, phase, flux in (
                (right, x, 1 << y, 2 * (x == L - 1), 0),
                (up, L + y, 1 << x, 1 + 2 * (y == M - 1),
                 (2 * (x % 2) - 1) * (y == M - 1))
            ):
                a, b = sorted((p, q))
                neighbors[a].append((b, i, bit, phase + 2 * (p > q), flux))
            diag = L * ((y + 1) % M) + (x + 1) % L
            faces.append((p, right, up, diag))

    records = Counter()
    projected = Counter()
    partners = [-1] * N
    stacks = [0] * (L + M)

    def visit(free, phase, flux):
        if free:
            low = free & -free
            i = low.bit_length() - 1
            free ^= low
            for j, index, bit, ph, winding in neighbors[i]:
                flag = 1 << j
                if not free & flag:
                    continue
                skip = (free & (flag - 1)).bit_count()
                stacks[index] ^= bit
                partners[i], partners[j] = j, i
                visit(free ^ flag, phase + ph + 2 * skip, flux + winding)
                stacks[index] ^= bit
            return
        assert phase % 2 == 0
        sign = 1 if phase % 4 == 0 else -1
        if flux == 0:
            assert sign == 1
        A = sum((partners[a] == b and partners[c] == d) or
                (partners[a] == c and partners[b] == d) for a, b, c, d in faces)
        records[flux, A] += 1
        projected[flux, A] += sign
        poly = (1,)
        for i, mask in enumerate(stacks):
            factor = stack(M if i < L else L, mask)
            if len(factor) > 1:
                poly = convolve(poly, factor)
        assert poly == tuple(comb(A, r) for r in range(A + 1))

    visit((1 << N) - 1, 0, 0)
    assert all(v == projected[f, a] for (f, a), v in records.items() if f == 0)
    zero = sum(v for (f, a), v in records.items() if f == 0)
    print(f"{L} x {M}   {sum(records.values()):8d}   {zero:8d}   "
          f"{sum(projected.values()):8d}   {max(a for f, a in records):3d}")


if __name__ == "__main__":
    print("L x M        total   zero flux  AP signed  max A")
    for shape in ((4, 4), (4, 6), (6, 4), (6, 6)):
        check(*shape)
    print("All zero-flux signs positive. All run polynomials agree.")
