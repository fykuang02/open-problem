"""Deterministic checks of the two ingredients. Python standard library only."""
from math import cos, exp, isqrt, log, log1p, pi, sqrt


def level(j):
    # floor(j*(sqrt(2)-1)/2) with exact handling of negative j
    if j < 0:
        return -1 - level(-j)
    return (isqrt(2 * j * j) - j) // 2


def hit(j):
    return level(j) - level(j - 1)


def conflict(r):
    assert r > 0
    # A positive multiple cannot have fractional part 1-rho.
    # Equality at the lower endpoint occurs exactly at r = 1.
    return r == 1 or (not hit(r) and not hit(r + 1))


def rotations(m):
    # Shifts of one infinite coding. Compare against the actual
    # pair test, without assuming any compatibility after an exchange.
    lo, hi = -80 * m, 80 * m
    bad = {r for r in range(1, 2 * m + 3) if conflict(r)}
    x = {j: hit(j) for j in range(lo - 2 * m, hi + 2 * m + 1)}
    assert all(t in (0, 1) for t in x.values())
    active = [[], []]
    for i in range(lo, hi):
        if x[i] + x[i + 1] != 1:
            continue
        target = i + x[i]
        if any(x[j] and abs(j - target) in bad
               for j in range(i - m, i + m + 2) if j not in (i, i + 1)):
            continue

        def new(j):
            return int(j == target) if j in (i, i + 1) else x[j]

        if all(any(new(j) for j in range(k, k + 5)) for k in range(i - 4, i + 2)):
            active[x[i]].append(i)
    for bonds in active:
        assert len(bonds) >= 2
        assert all(b - a > m for a, b in zip(bonds, bonds[1:]))
    assert 0 in active[1] and x[-4] == x[5] == 1
    # Confirm a bounded count of newly conflicting exterior positions
    # in the sampled rotation, using the allowed phase interval argument.
    largest = 0
    for s in (-1, 1):
        for k in range(2, 75):
            block = [s * r for r in range(k * m, (k + 1) * m)]
            count = sum(x[j] and conflict(abs(j - 1)) for j in block)
            largest = max(count, largest)
    # In this special exact phase-zero coding no exterior co-hit
    # occurs at phase zero. Also sample a nearby nonzero phase.
    i = next(j for j in active[1] if j != 0)
    for k in range(-60, 60):
        start = k * m
        if start <= i + m + 1 and start + m > i - m:
            continue
        count = sum(x[j] and conflict(abs(j - i - 1))
                    for j in range(start, start + m))
        largest = max(count, largest)
    assert largest <= 4
    print(m, len(active[0]), len(active[1]), largest)


def entropy():
    rho = (sqrt(2) - 1) / 2
    total = 0
    for t in (1, 3, 20, 200):
        for j in range(361):
            z = t * (cos(2 * pi * j / 360) - cos(pi * rho))
            upper = max(z, 0) + log1p(exp(-abs(z)))
            assert upper <= max(z, 0) + exp(-abs(z)) + 1e-12
            for k in range(101):
                p = k / 100
                h = -sum(a * log(a) for a in (p, 1 - p) if a)
                assert h + p * z <= upper + 1e-12
                total += 1
    print("binary entropy comparisons", total)


if __name__ == "__main__":
    print("m, counts 01 and 10, max exterior conflicts per sample block")
    for radius in (10, 20, 40, 80, 160):
        rotations(radius)
    entropy()
