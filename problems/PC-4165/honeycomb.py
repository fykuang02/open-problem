"""Stationary honeycomb dimers on a cylinder, with no burn-in.

A black vertex (x,t) chooses one of the white neighbors (x,t),
(x,t+1),(x+1,t+1) in that order. Encode its choice as 0, 1 or 2.
Use a fixed N=2W/3 particles. See sampler.md for the determinant identities.
Floating point implementation. No claim of certified rounding error.
"""
import math
import numpy as np
from numba import njit
from threadpoolctl import threadpool_limits


def modes(width):
    if width < 6 or width % 3:
        raise ValueError("use a multiple of three, at least six")
    particles = 2 * width // 3
    # Antiperiodic twist for the even particle number. The extra site is
    # evaluated on the lift so a jump through the seam has the right sign.
    theta = (np.arange(particles // 2) + 0.5) * (2.0 * np.pi / width)
    x = np.arange(width + 1)
    z = np.outer(x, theta)
    basis = np.column_stack([np.cos(z), np.sin(z)]) * math.sqrt(2.0 / width)
    basis[-1] = -basis[0]
    return np.ascontiguousarray(basis)


def initial(basis, rng):
    """Sample a projection process by orthogonal elimination."""
    vectors = basis[:-1].copy()
    sites = []
    for left in range(vectors.shape[1], 0, -1):
        weight = np.einsum("ij,ij->i", vectors, vectors)
        assert abs(weight.sum() - left) < 1.e-8
        i = int(rng.choice(len(weight), p=weight / weight.sum()))
        sites.append(i)
        if left > 1:
            u = vectors[i].copy()
            u[-1] += math.copysign(math.sqrt(weight[i]), u[-1])
            u /= np.linalg.norm(u)
            vectors = vectors[:, :-1] - 2.0 * np.outer(vectors @ u, u[:-1])
    assert len(set(sites)) == len(sites)
    return np.array(sorted(sites), dtype=np.int64)


@njit
def pivots(kernel, coins):
    """Sample row choices in a determinant, using successive Schur complements."""
    n = kernel.shape[0]
    jumps = np.empty(n, dtype=np.int64)
    for i in range(n):
        p = kernel[i, i]
        if not -1.e-7 < p < 1.0 + 1.e-7:
            raise ArithmeticError("unstable conditional probability")
        jump = coins[i] < p
        jumps[i] = int(jump)
        denominator = p if jump else p - 1.0
        for j in range(i + 1, n):
            ratio = kernel[j, i] / denominator
            for k in range(i + 1, n):
                kernel[j, k] -= ratio * kernel[i, k]
    return jumps


def transition(basis, sites):
    right = basis[sites + 1]
    row_sum = basis[sites] + right
    return np.ascontiguousarray(np.linalg.solve(row_sum.T, right.T).T)


def sample(width, height, rng):
    basis = modes(width)
    out = np.zeros((height, width), dtype=np.int8)
    with threadpool_limits(limits=1, user_api="blas"):
        sites = initial(basis, rng)
        for t in range(height):
            jumps = pivots(transition(basis, sites), rng.random(len(sites)))
            out[t, sites] = 1 + jumps
            sites = np.sort((sites + jumps) % width)
            if np.any(np.diff(sites) == 0):
                raise ArithmeticError("collision")
    return out


@njit
def closed_loops(choices):
    """Return length, winding, horizontal span, vertical span, area, min row.

    Height and width are measured in units of the triangular face lattice.
    Area is in faces for contractible loops and ignored for the others.
    Open paths ending on the two observation cuts are removed.
    """
    rows, width = choices.shape
    total = 2 * rows * width
    neighbors = np.full((total, 2), -1, dtype=np.int64)
    degree = np.zeros(total, dtype=np.int64)
    for t in range(rows):
        for x in range(width):
            i = 2 * (t * width + x)
            for kind in range(3):
                if choices[t, x] == kind:
                    continue
                T = t + int(kind > 0)
                if T >= rows:
                    continue
                X = (x + int(kind == 2)) % width
                j = 2 * (T * width + X) + 1
                assert degree[i] < 2 and degree[j] < 2
                neighbors[i, degree[i]] = j
                neighbors[j, degree[j]] = i
                degree[i] += 1
                degree[j] += 1

    seen = np.zeros(total, dtype=np.uint8)
    for start in range(total):
        if degree[start] == 2 or seen[start]:
            continue
        prev, v = -1, start
        while v >= 0:
            seen[v] = 1
            w = neighbors[v, 0]
            if w == prev:
                w = neighbors[v, 1]
            prev, v = v, w

    loops = np.zeros((total // 6, 6), dtype=np.float64)
    count = 0
    for start in range(total):
        if seen[start]:
            continue
        prev, v = -1, start
        # Coefficients in the oblique lattice basis multiplied by 3.
        a, b = 0, 0
        left, right = 0, 0
        bottom, top = 0, 0
        min_row = start // (2 * width)
        length, twice_area = 0, 0
        while True:
            assert not seen[v] and degree[v] == 2
            seen[v] = 1
            w = neighbors[v, 0]
            if w == prev:
                w = neighbors[v, 1]
            dx = (w // 2 % width) - (v // 2 % width)
            if dx > 1:
                dx -= width
            if dx < -1:
                dx += width
            dt = w // (2 * width) - v // (2 * width)
            sign = 1 - 2 * (v % 2)
            da, db = 3 * dx - sign, 3 * dt - 2 * sign
            twice_area += a * db - b * da
            a += da
            b += db
            left, right = min(left, 2*a-b), max(right, 2*a-b)
            bottom, top = min(bottom, b), max(top, b)
            length += 1
            prev, v = v, w
            if v == start:
                break
        assert b == 0 and a % (3 * width) == 0
        winding = a // (3 * width)
        assert abs(winding) <= 1 and length % 2 == 0
        assert winding or twice_area % 18 == 0
        loops[count, 0] = length
        loops[count, 1] = winding
        loops[count, 2] = (right - left) / 6.
        loops[count, 3] = (top - bottom) * math.sqrt(3.) / 6.
        loops[count, 4] = abs(twice_area) / 18. if not winding else 0.
        loops[count, 5] = min_row
        count += 1
    return loops[:count]


if __name__ == "__main__":
    from time import perf_counter
    gen = np.random.default_rng(1001)
    for W in (12, 48, 96, 192):
        before = perf_counter()
        table = sample(W, 4 * W, gen)
        circles = closed_loops(table)
        print(W, 4 * W, len(circles), (circles[:, 1] != 0).sum(),
              "seconds", round(perf_counter() - before, 3))
