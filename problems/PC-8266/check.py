"""Exact finite checks for PC-8266. Run with python -B -I check.py.

A particle is a spin up, encoded by 1. The finite graph is a rectangle
in the Young lattice. The XX series uses the unrestricted lattice instead.
No estimate of an asymptotic exponent is made here.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import factorial, prod


def neighbors(shape, height, width):
    """Young diagrams differing by one box inside height x width."""
    rows = shape + (0,) * (height - len(shape))
    for j, size in enumerate(rows):
        if size < (rows[j - 1] if j else width):
            yield rows[:j] + (size + 1,) + shape[j + 1:]
        if size > (rows[j + 1] if j + 1 < height else 0):
            yield rows[:j] + ((size - 1,) if size > 1 else ()) + shape[j + 1:]


def diagram(bits):
    # Each particle contributes the number of holes strictly to its left.
    rows = [bits[:j].count(0) for j, bit in enumerate(bits) if bit]
    return tuple(x for x in reversed(rows) if x)


def diagonal(shape):
    return sum(size >= i for i, size in enumerate(shape, 1))


def spin_column(bits):
    """Matrix column of 2H from 1/2 - 2 Sz Sz - S+ S- - S- S+."""
    col = Counter()
    for j, (a, b) in enumerate(zip(bits, bits[1:])):
        col[bits] += (1 - (2 * a - 1) * (2 * b - 1)) // 2
        if a != b:
            col[bits[:j] + (b, a) + bits[j + 2:]] -= 1
    return col


def finite_checks():
    count = 0
    for left in range(1, 6):
        for right in range(1, 6):
            length = left + right
            seen = set()
            for occupied in combinations(range(length), left):
                bits = tuple(int(j in occupied) for j in range(length))
                shape = diagram(bits)
                assert shape not in seen
                seen.add(shape)
                inversions = sum(i < j and bits[i] == 0 and bits[j] == 1
                                 for i in range(length) for j in range(length))
                q = sum(bits[left:])
                assert inversions == sum(shape) >= q * q
                assert diagonal(shape) == q
                adj = list(neighbors(shape, left, right))
                assert all(abs(sum(y) - inversions) == 1 for y in adj)
                assert len(adj) <= 1 or (len(adj) - 1) ** 2 <= 8 * inversions
                laplacian = {y: -1 for y in adj}
                laplacian[shape] = len(adj)
                transformed = {diagram(y): a for y, a in spin_column(bits).items()}
                assert transformed == laplacian
                count += 1
    print(f"Open chains, 1..5 sites per side: {count} configurations and 2H columns OK")


def square_checks():
    print("m  m^2  H_square  shortest_paths  leading_amplitude_modulus_coefficient")
    for m in range(1, 5):
        start = (1,) * m + (0,) * m
        end = tuple(reversed(start))
        state = Counter({start: 1})
        n = m * m
        for _ in range(n):
            assert state[end] == 0
            new = Counter()
            for bits, amp in state.items():
                for other, coef in spin_column(bits).items():
                    new[other] += amp * coef
            state = new
        hook = prod(factorial(m + i) // factorial(i) for i in range(m))
        paths = (-1) ** n * state[end]
        assert paths * hook == factorial(n)
        coeff = Fraction(paths, 2 ** n * factorial(n))
        assert coeff == Fraction(1, 2 ** n * hook)
        print(m, n, hook, paths, coeff)


def xx_checks(order=16):
    # A is the unweighted adjacency, u=tau/2 for the positive series.
    # [exp(u A)]_{lambda,empty} = exp(u^2/2) f^lambda u^k/k!,
    # where k=|lambda| and f^lambda counts upward paths.
    # A box of side order contains every diagram reachable in <= order steps.
    walks = Counter({(): 1})
    first = {}
    tests = 0
    for n in range(order + 1):
        level = {x: v for x, v in walks.items() if sum(x) == n}
        assert sum(v * v for v in level.values()) == factorial(n)
        first.update(level)
        for x, v in first.items():
            k = sum(x)
            h, odd = divmod(n - k, 2)
            expected = 0 if odd else Fraction(v, factorial(k) * 2 ** h * factorial(h))
            assert Fraction(walks[x], factorial(n)) == expected
            tests += 1
        if n == order:
            break
        new = Counter()
        for x, v in walks.items():
            for y in neighbors(x, order, order):
                new[y] += v
        walks = new
    print(f"XX adjacency exponential through order {order}: {tests} coefficients OK")
    print(f"Sum of squared upward path counts equals k! for k=0..{order}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so the exact checks are enabled.")
    finite_checks()
    square_checks()
    xx_checks()
    print("All finite identities passed.")
