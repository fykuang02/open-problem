"""Independent integer checks for the subfamily cost and scalar margins."""
from fractions import Fraction as Q
from math import factorial, lcm


def lower_exp(x, m):
    return sum(x**j / factorial(j) for j in range(m + 1))


# Truncations from below at positive arguments.
assert lower_exp(Q(3, 4), 2) > 2
assert lower_exp(Q(7, 3), 6) > 10
assert lower_exp(Q(4), 4) > 24
assert 5 + 5*Q(7, 3) + 4*Q(3, 4) < 20
assert Q(3*1154, 100000) < Q(1, 18)
assert 98 - Q(400, 3) < -35 and 49 - Q(400, 3) < -1
assert Q(1, 2**34) < Q(1, 8)
print("scalar margins passed")


def verify(n):
    # A bit at i-1 represents site i (spins) or bond i (walls).
    scale = lcm(*range(1, n))**2
    assert all(scale % (r*r) == 0 for r in range(1, n))
    # For a set S of sites, XOR with a shift counts cuts at each range.
    energy = [
        sum((((s ^ (s >> r)) & ((1 << (n-r)) - 1)).bit_count())
            * (scale // (r*r)) for r in range(1, n))
        for s in range(1 << n)
    ]
    # 1 + H_(ell-1) >= 1 + log(ell).
    upper = [0] + [scale + sum(scale // r for r in range(1, length))
                   for length in range(1, n + 1)]
    ntests = 0
    for mask in range(1, 1 << (n-1)):
        walls = [j for j in range(1, n) if mask & (1 << (j-1))]
        # Each tuple stores F_C, the wall mask of C and a scaled cost.
        subsets = [(0, 0, 0)]
        while walls:
            marks = [0, *walls, n]
            length, a, b = min((y-x, x, y) for x, y in zip(marks, marks[1:]))
            ends = sum(1 << (j-1) for j in (a, b) if 0 < j < n)
            assert ends
            walls = [j for j in walls if j not in (a, b)]
            interval = ((1 << length)-1) << a
            subsets += [(s ^ interval, u | ends, v + upper[length])
                        for s, u, v in subsets]
        assert subsets[-1][1] == mask
        for s, u, v in subsets[1:]:
            assert ((s ^ (s >> 1)) & ((1 << (n-1))-1)) == u
            assert 3 * energy[s] >= v
            ntests += 1
    return ntests


if __name__ == '__main__':
    assert __debug__
    total = sum(verify(n) for n in range(2, 13))
    assert total == 52813
    print("exact subfamily checks, sizes 2..12", total)
    print("exact subfamily checks, size 13", verify(13))
