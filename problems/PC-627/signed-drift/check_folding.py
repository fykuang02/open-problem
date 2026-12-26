"""Exact checks of the reflection inequalities on a periodic Ising ladder.

The C8 x K2 graph has one edge per rung.  The weights for agreement
relative to disagreement are 2 on each cycle and 3 on a rung.  The site
weights for + relative to - are 1, 2, 4, i.e. exp(2h).  No floating-point
arithmetic is used.  The finite example does not establish the limits.
"""

from fractions import Fraction
from itertools import product


LENGTH = 8
SIZE = 2 * LENGTH
FIELDS = (1, 2, 4)


def require(condition, description):
    if not condition:
        raise ArithmeticError(description)


def moments():
    edges = [
        (x + row * LENGTH, (x + 1) % LENGTH + row * LENGTH, 2)
        for x in range(LENGTH)
        for row in range(2)
    ]
    edges += [(x, x + LENGTH, 3) for x in range(LENGTH)]
    partition = [0] * len(FIELDS)
    raw = [[0] * SIZE for _ in FIELDS]
    mixed = [0] * SIZE
    count = 0

    for spins in product((-1, 1), repeat=SIZE):
        weight = 1
        for x, y, factor in edges:
            if spins[x] == spins[y]:
                weight *= factor
        total = sum(spins)
        plus_count = (total + SIZE) // 2
        pairs = [spins[0] * spin for spin in spins]
        for j, field in enumerate(FIELDS):
            tilted = weight * field**plus_count
            partition[j] += tilted
            for k, pair in enumerate(pairs):
                raw[j][k] += tilted * pair
        for k, pair in enumerate(pairs):
            mixed[k] += weight * pair * total**2
        count += 1

    require(count == 2**SIZE, "incomplete enumeration")
    g = [
        [Fraction(value, partition[j]) for value in row]
        for j, row in enumerate(raw)
    ]
    chi = sum(g[0])
    t_squared = Fraction(mixed[0], partition[0])
    require(t_squared == SIZE * chi, "transitive susceptibility")
    # Equation (3) of folding.md, computed from the spin covariance.
    a = [
        (Fraction(value, partition[0]) - g[0][k] * t_squared) / (2 * chi**2)
        for k, value in enumerate(mixed)
    ]
    return count, g, a


def verify():
    count, g, a = moments()
    for k in range(SIZE):
        require(0 <= a[k] <= 1 - g[0][k], f"independent-copy bound at {k}")

    # This checks the axial sequence in the example through half a period.
    # The general monotonicity proof in the note uses an infinite tail.
    q = [a[k] / (1 - g[0][k]) for k in range(1, LENGTH // 2 + 1)]
    require(q == sorted(q), "axial sequence in the ladder example")
    for k in range(1, LENGTH // 4 + 1):
        require(q[2 * k - 1] <= 4 * q[k - 1], f"doubling at {k}")

    reflected = 0
    for m in range(LENGTH // 2):
        for y in (0, LENGTH):
            # Reflection sends 0 to 2m+1 on its own cycle.
            diff = [row[m + y] - row[m + y + 1] for row in g]
            denom = [1 - row[2 * m + 1] for row in g]
            require(min(denom) > 0, f"reflection denominator at {m}")
            ratio = [num / den for num, den in zip(diff, denom)]
            for values in (diff, ratio):
                require(
                    values == sorted(values, reverse=True) and min(values) >= 0,
                    f"field comparison (2) at m={m}, y={y}",
                )
            require(
                (a[m + y + 1] - a[m + y]) * denom[0] >= diff[0] * a[2 * m + 1],
                f"zero-field response (4) at m={m}, y={y}",
            )
            reflected += 1
    print(f"C8 x K2: {count} spin configurations, {len(FIELDS)} field weights")
    print(f"{reflected} reflected pairs, {SIZE} normalized covariance bounds")
    print(f"{len(q)} axial terms, {LENGTH // 4} doublings: passed")


if __name__ == "__main__":
    verify()
