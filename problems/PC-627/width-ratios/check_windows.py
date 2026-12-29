"""Regression tests for windows.md. Standard library, synthetic data only.

Symmetric finite flows test detailed balance and cell normalization. A
positive sawtooth profile on a rational mesh tests the one-sided steps
of the quadrature and the window bound. No spin observables or critical
exponents are inferred by these finite tests.
"""

from fractions import Fraction as Q
from itertools import product


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def experiment(sides, seed):
    """Two cells per axis, including negative coordinates and a dead origin."""
    boxes = {}
    for b in product((-1, 0), repeat=3):
        boxes[b] = tuple(product(*(range(i * n, (i + 1) * n)
                                   for i, n in zip(b, sides))))
    zero = (0, 0, 0)
    x = (1, 0, 0)
    sites = [v for box in boxes.values() for v in box if v != zero]

    def flow(i, j):
        return 12 + ((i + j) * seed + i * j) % 11

    k = sites.index(x)
    totals = [sum(flow(i, j) for j in range(len(sites)))
              for i in range(len(sites))]
    norm = max(totals)
    a, mu, r = {zero: Q(0)}, {zero: Q(0)}, {zero: Q(0)}
    for i, y in enumerate(sites):
        a[y] = Q(totals[i], norm)
        mu[y] = Q(flow(k, i), totals[k])
        r[y] = Q(flow(i, k), totals[i])
        require(a[y] * r[y] == Q(totals[k], norm) * mu[y], "balance")
    require(sum(mu.values()) == 1, "normalization")
    return boxes, a, mu, r, a[x]


def check_return_laws():
    cases = [experiment((2, 4, 2), 3), experiment((4, 2, 4), 7)]
    comparisons = 0
    for boxes, a, mu, r, ax in cases:
        n = len(next(iter(boxes.values())))
        direct = target = Q(0)
        for cell in boxes.values():
            mass = sum(mu[y] for y in cell)
            target += mass * sum(a[y] for y in cell) / n
            direct += sum(mu[y] * mass / (n * r[y]) for y in cell if mu[y])
        require(ax * direct == target and 0 < target <= 1, "single cell law")

        for boxes2, a2, mu2, r2, ax2 in cases:
            n2 = len(next(iter(boxes2.values())))
            for permuted in (False, True):
                direct = target = Q(0)
                for b, cell in boxes.items():
                    other = boxes2[tuple(-1-i for i in b) if permuted else b]
                    direct += sum(mu[y] * r2[u] / r[y] for y in cell if mu[y]
                                  for u in other) / n2
                    target += (sum(a[y] for y in cell) / n *
                               sum(mu2[u] / a2[u] for u in other if mu2[u]))
                target *= ax2 / ax
                require(Q(n2, n) * direct == target, "two-shape identity")
                if n != n2:
                    require(direct != target, "missing volume must be detected")
                comparisons += 1
    return comparisons


def g(t, period, rise):
    # Continuous, with slope rise on the way up and a much steeper descent.
    u = (t - 1) % period
    return 1 + rise * min(u, 15 * (period - u))


def check_grid():
    count = 0
    for m, h in product((3, 17, 113), (Q(1), Q(1, 3), Q(1, 8))):
        height = lambda tau: tau / g(tau, 2, 2)
        last = Q(0)
        for j in range(72):
            left = 1 + j * h
            right = left + h
            step_sum = Q(0)
            for k in range(8):
                t = left + h * Q(2*k + 1, 16)
                value = height(t)
                require(height(left) <= (1 + 2*h) * value and
                        value <= (1 + 2*h) * height(right), "one-sided step")
                step_sum += t / (m*m + t**4)
                count += 1
            # For a translation by h the density can shrink by at most
            # (1+h)^3, a sharper bound than exp(3h) for this finite test.
            require(last <= (1 + h)**3 * step_sum, "shifted weight")
            last = step_sum
    return count


def check_windows():
    # Use integer multiples of 1/4 for all witnesses. The translated
    # summation domain for B includes the final q extra grid units.
    step = Q(1, 4)
    ga = lambda t: g(t, 2, 2)
    gb = lambda t: g(t, 20, 5)
    witnesses = absent = 0
    for m, q, z in product((3, 19), (1, 2, 4), (1, 3)):
        H = lambda t: t*t / (m*m + t**4)
        grid = [1 + i * step for i in range(257 + 4*q)]
        a_mass = b_mass = Q(0)
        for i, t in enumerate(grid[:257]):
            lo_a = min(v / ga(v) for v in grid[i:i + 4*q + 1])
            hi_b = max(v / gb(v) for v in grid[max(0, i-4*z*q):i+4*q+1])
            if lo_a > z * hi_b:
                absent += 1
                continue
            witnesses += 1
            a_mass += H(t) / ga(t)
            if t < q:
                require(gb(t) <= 6*q * ga(t), "small-level case")
            else:
                require(gb(t+q) <= (2*z*(ga(t)+2*q) + 5*(1+z)*q),
                        "shifted comparison")
                require(H(t) <= 16 * H(t+q), "translated density")
        b_mass = sum(H(t) / gb(t) for t in grid)
        # 2z(1+2q)+5(1+z)q <= 16zq and the shift costs at most 16.
        require(a_mass <= (6 + 16*16) * z*q*b_mass, "window sum")
    require(witnesses and absent, "both event branches")
    return witnesses, absent


if __name__ == "__main__":
    print("Two-shape identities", check_return_laws())
    print("One-sided cell comparisons", check_grid())
    print("Window events (present, absent)", check_windows())
