"""Certified signed-chain examples for YM-E8. Run with python -I verify_chain.py.

Each endpoint of a matrix interval is stored as an integer times 2**(-bits).
All entries are nonnegative. Thus a product of lower endpoints, rounded down,
is a lower bound, and the upper endpoints work analogously with upward
rounding. Dot products use unbounded integers with one rounding at the end.
Only the input matrices, normalized observables and checks use fractions.
"""

from fractions import Fraction as F
from operator import mul


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def power_bounds(matrix, period, precision_period=0):
    """Enclose all entries of a nonnegative substochastic matrix to this power."""
    # Allow for error growth in the power and the final rescaling by period.
    # The actually attained widths are checked, so no error model is assumed.
    bits = 2 * max(period, precision_period).bit_length() + 96
    scale = 1 << bits
    check(all(len(row) == len(matrix) and min(row) >= 0 and sum(row) <= 1
              for row in matrix), "input is not substochastic")

    def endpoint(upper):
        offset = scale - 1 if upper else 0

        def product(left, right):
            columns = list(zip(*right))
            return [[(sum(map(mul, row, col)) + offset) >> bits
                     for col in columns] for row in left]

        def encode(x):
            a, b = x.numerator * scale, x.denominator
            return (a + (b - 1 if upper else 0)) // b

        base = [[encode(x) for x in row] for row in matrix]
        result = base
        for digit in bin(period)[3:]:  # The leading one is already in result.
            result = product(result, result)
            if digit == "1":
                result = product(result, base)
        return result

    lower, upper = endpoint(False), endpoint(True)
    return [[(F(a, scale), F(b, scale)) for a, b in zip(lrow, urow)]
            for lrow, urow in zip(lower, upper)]


def observables(diag, stationary, period, n):
    """Enclose M/n times TV and the excess probability of level zero."""
    low_z = sum(x for x, _ in diag)
    high_z = sum(y for _, y in diag)
    check(0 < low_z <= high_z, "invalid partition function")
    factor = F(period, n)
    differences = [(factor * (x / high_z - p), factor * (y / low_z - p))
                   for (x, y), p in zip(diag, stationary)]
    # If [a,b] straddles zero the lower bound on the absolute value is zero.
    tv = (sum(max(0, a, -b) for a, b in differences) * F(1, 2),
          sum(max(-a, b) for a, b in differences) * F(1, 2))
    # Levels are consecutive, with either one or two states per level.
    # These strict signs prove that level zero attains TV for the tested sizes.
    multiplicity = len(diag) // (n + 1)
    zero = differences[:multiplicity]
    check(all(a > 0 for a, _ in zero)
          and all(b < 0 for _, b in differences[multiplicity:]),
          "could not certify the level-zero maximizing event")
    event = (sum(a for a, _ in zero), sum(b for _, b in zero))
    return tv, event


def overlap(left, right):
    check(max(left[0], right[0]) <= min(left[1], right[1]),
          "independent enclosures disagree")


def check_full(n, period, pi, h2, diag, values):
    """Construct every signed transition directly, without sector decomposition."""
    states = [(i, s) for i in range(n + 1) for s in (-1, 1)]
    b = F(1, 16 * n * n)
    a = 1 - F(1, n) - b
    eta = pi[-1] ** 2
    stationary = [pi[i] / 2 for i, _ in states]
    kernel = []
    for i, s in states:
        row = []
        for j, t in states:
            level = (a * (j == max(0, i - 1)) + b * (j == min(n, i + 1))
                     + F(i == j, n))
            sign = F(1, 2) if n in (i, j) else int(s == t)
            row.append((1 - eta) * level * sign + eta * pi[j] / 2)
        check(min(row) > 0 and sum(row) == 1, "invalid signed transition")
        kernel.append(row)

    # H(2) = tr(P^2 (I + sign_flip)/2) in the full state space.
    h2_full = sum(x * (kernel[j][i] + kernel[j][i ^ 1])
                  for i, row in enumerate(kernel) for j, x in enumerate(row)) / 2
    check(h2_full == h2, "neutral trace mismatch")
    power = power_bounds(kernel, period)
    signed_diag = [row[i] for i, row in enumerate(power)]
    for i, entry in enumerate(signed_diag):
        overlap(entry, tuple(x / 2 for x in diag[i // 2]))
    for pair, other in zip(values, observables(signed_diag, stationary, period, n)):
        overlap(pair, other)


def certify(n):
    denominator = 16 * n * n
    ratio = denominator - 16 * n - 1
    weights = [ratio ** (n - i) for i in range(n + 1)]
    period = sum(weights)
    pi = [F(w, period) for w in weights]
    eta = pi[n] ** 2
    check(pi[n] * period == 1, "period mismatch")

    # Original row-stochastic coordinates. Only the odd block omits level n.
    k = [[F(0) for _ in pi] for _ in pi]
    for i, row in enumerate(k):
        if i > 0:
            row[i - 1] = F(ratio, denominator)
        if i < n:
            row[i + 1] = F(1, denominator)
        row[i] = 1 - sum(row)
    neutral = [[(1 - eta) * x + eta * p for x, p in zip(row, pi)] for row in k]
    odd = [[(1 - eta) * x for x in row[:-1]] for row in k[:-1]]
    for i, row in enumerate(neutral):
        check(sum(row) == 1 and min(row) > 0, "invalid mixed neutral transition")
        for j, x in enumerate(row):
            check(pi[i] * x == pi[j] * neutral[j][i], "detailed balance failed")
    h2 = sum(x * neutral[j][i] for i, row in enumerate(neutral)
             for j, x in enumerate(row))
    check(1 < h2 < F(3, 2), "neutral trace outside the claimed range")
    even_power = power_bounds(neutral, period)
    odd_power = power_bounds(odd, period)
    diag = [tuple(x + y for x, y in zip(even_power[i][i], odd_power[i][i]))
            for i in range(n)] + [even_power[n][n]]
    values = observables(diag, pi, period, n)
    if n in (4, 6):
        check_full(n, period, pi, h2, diag, values)
    tv, event = values
    overlap(tv, event)
    return (h2 - 1, h2 - 1), tv, event


def display(pair, places=14):
    """Format rational endpoints outwards using integer decimal operations."""
    a, b = pair
    check(0 < a <= b and b - a < F(1, 10 ** 18), "insufficient precision")
    unit = 10 ** places

    def fixed(x):
        return f"{x // unit}.{x % unit:0{places}d}"

    return f"[{fixed(a * unit // 1)}, {fixed(-(-b * unit // 1))}]"


if __name__ == "__main__":
    print("n   H(2)-1   M*d_0/n   M*event/n")
    for size in (4, 6, 8, 12, 16, 24):
        print(size, *(display(pair) for pair in certify(size)), flush=True)
    print("Only level zero has positive excess at every tested size.")
    print("Full signed kernel cross-checks passed for n = 4, 6.")
