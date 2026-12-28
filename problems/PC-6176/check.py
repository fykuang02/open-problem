"""Finite checks of the Pauli transition rule and the scalar moment comparison."""
from itertools import combinations, product
from math import prod
from fractions import Fraction


def growth(n):
    # Binary masks for unchanged spectator sites. Exhaust all endpoint Pauli labels.
    r = [min(i + 1, n - i) for i in range(n)]
    count = 0
    for i, j in combinations(range(n), 2):
        for mask in range(1 << n):
            if mask & ((1 << i) | (1 << j)):
                continue
            other = [r[k] for k in range(n) if mask >> k & 1]
            for a, b in product(range(4), repeat=2):
                old = max([0] + other + [r[i] * bool(a), r[j] * bool(b)])
                for c, d in product(range(1, 4), repeat=2):
                    if (a not in (0, c)) == (b not in (0, d)):
                        continue
                    new = other + [r[i]] * bool(a ^ c) + [r[j]] * bool(b ^ d)
                    if max(new) <= old:
                        continue
                    top, second = sorted(new, reverse=True)[:2]
                    assert top > second == old
                    assert (bool(a), bool(b)) in ((False, True), (True, False))
                    assert top - old <= min(j - i, n - (j - i))
                    count += 1
    return count


def multiply(left, right):
    # Integer coefficients times powers of i. Index 0 denotes I, 1,2,3 denote X,Y,Z.
    out = {}
    for u, a in left.items():
        for v, b in right.items():
            w = tuple(x ^ y for x, y in zip(u, v))
            sign = prod(1 if not x*y or x == y else
                        1j if (y-x) % 3 == 1 else -1j for x, y in zip(u, v))
            out[w] = out.get(w, 0) + a*b*sign
    return out


def moments():
    rows = ((2, -1, 1), (1, 1, -1), (-1, 2, -1), (1, -1, 2))
    zero = (0, 0, 0)
    total = {}
    for k, row in enumerate(rows):
        op = {}
        for j, a in enumerate(row):
            label = list(zero)
            label[j] = 1 + (k + 2*j) % 3
            op[tuple(label)] = a
        for w, c in multiply(op, op).items():
            total[w] = total.get(w, 0) + c
    power = {zero: 1}
    for p in range(1, 6):
        power = multiply(power, total)
        q = power[zero]
        assert q.imag == 0 and q.real.is_integer()
        rhs = sum(Fraction(2**x.count(-1), 27) *
                  sum(sum(abs(a)*v for a, v in zip(row, x))**2 for row in rows)**p
                  for x in product((-1, 2), repeat=3))
        assert 0 < q.real <= rhs
        print(f"p={p}   normalized trace={int(q.real)}   scalar moment={rhs}")


if __name__ == "__main__":
    for n in (4, 8):
        print(f"N={n}   growing transitions (spectator masks)={growth(n)}")
    moments()
