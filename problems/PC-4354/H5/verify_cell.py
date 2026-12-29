"""Exact, stand-alone H5 plaquette certificate. Requires Python 3.10+ only."""

from itertools import product

S = 10**13
U_NUM, U_DEN = 13_173_519_889, 5_000_000_000
LOW2 = -35_483_922_951_465
LOW4 = -25_612_745_572_427
HIGH2, HIGH4 = LOW2 + 1, LOW4 + 1
# Strict lower bounds times 10^8, omitting the two ground states.
GAPS = (453551003, 204195116, 154839229, 1954657, 20242653,
        166713281, 329517247, 698470988, 1112585499)
EDGES = [(x, y) for x, y in product(range(4), repeat=2) if x ^ y in (1, 2)]


def check(ok, why):
    if not ok:
        raise ArithmeticError(why)


def divide(x, y):
    q, r = divmod(x, y)
    check(r == 0, "nonexact division")
    return q


def act(mask, k, create=False):
    bit = 1 << k
    if bool(mask & bit) == create:
        return mask, 0
    return mask ^ bit, (-1)**((mask & (bit - 1)).bit_count())


def block(a, b):
    basis = [m for m in range(256)
             if (m & 85).bit_count() == a and (m & 170).bit_count() == b]
    index = {m: j for j, m in enumerate(basis)}
    h = [[0]*len(basis) for _ in basis]
    for j, m in enumerate(basis):
        doubles = (m & (m >> 1) & 85).bit_count()
        h[j][j] = divide(U_NUM*S, U_DEN) * doubles
        for x, y in EDGES:
            for spin in (0, 1):
                f, p = act(m, 2*y + spin)
                g, q = act(f, 2*x + spin, create=True)
                if p*q:
                    h[index[g]][j] -= S*p*q
    check(all(row == list(col) for row, col in zip(h, zip(*h))), "symmetry")
    return basis, h


def eliminate(h, t, anchor=0):
    """Count eigenvalues below t and return a scaled inverse column."""
    n = len(h)
    a = [row[:] + [int(i == anchor)] for i, row in enumerate(h)]
    for i in range(n):
        a[i][i] -= t
    previous, count = 1, 0
    for k in range(n):
        pivot = a[k][k]
        check(pivot != 0, ("zero leading minor", n, k, t))
        count += int(pivot*previous < 0)
        for i in range(k+1, n):
            for j in range(k+1, n+1):
                a[i][j] = divide(pivot*a[i][j] - a[i][k]*a[k][j], previous)
        previous = pivot

    # previous is now det(h - t I). Back substitute with this multiplier.
    v = [0]*n
    for i in reversed(range(n)):
        rest = sum(a[i][j]*v[j] for j in range(i+1, n))
        v[i] = divide(previous*a[i][n] - rest, a[i][i])
    check(all(sum(r*x for r, x in zip(row, v)) - t*v[i] ==
              previous*int(i == anchor) for i, row in enumerate(h)), "residual")
    return count, v, previous


def norm2(v):
    return sum(x*x for x in v)


def raw_pair(b2, v2, b4, v4):
    """Integer contraction of the ordered bond sum between unnormalized vectors."""
    left = dict(zip(b2, v2))
    total = 0
    for m, r in zip(b4, v4):
        for x, y in EDGES:
            eta = 1 if x ^ y == 2 else -1
            for spin in (0, 1):
                f, p = act(m, 2*y + 1 - spin)
                g, q = act(f, 2*x + spin)
                if p*q:
                    total += eta * (1 - 2*spin) * p*q * r * left[g]
    return total


def main():
    check(len(EDGES) == 8, "wrong cell geometry")
    blocks = {key: block(*key) for key in product(range(5), repeat=2)}
    check(sorted(m for b, _ in blocks.values() for m in b) == list(range(256)),
          "basis partition")
    vectors = {}
    for key, lo, hi, mask in [((1, 1), LOW2, HIGH2, 36),
                              ((2, 2), LOW4, HIGH4, 105)]:
        b, h = blocks[key]
        count, v, det = eliminate(h, lo, b.index(mask))
        check(count == 0 and eliminate(h, hi)[0] == 1, ("isolation", key))
        vectors[key] = b, v, det
        print(f"{lo} < {S} * E{sum(key)} < {hi}")

    # Bracket 2*S*mu and S*e, where e = E2 - 2*mu.
    ml, mh = LOW4 - HIGH2, HIGH4 - LOW2
    el, eh = 2*LOW2 - HIGH4, 2*HIGH2 - LOW4
    print(f"{ml} < {2*S} * mu < {mh}")
    print(f"{el} < {S} * e < {eh}")
    unit = divide(S, 10**8)
    check(min(GAPS) == GAPS[3] and GAPS[3] > 0, "minimum")
    for key, (_, h) in blocks.items():
        n = sum(key)
        limit = eh + (n*mh + 1)//2 + GAPS[n]*unit
        expected = int(key in vectors)
        check(eliminate(h, limit)[0] == expected, ("gap", key))
        if n == 3 and key in ((1, 2), (2, 1)):
            upper_test = el + (n*ml)//2 + (GAPS[n] + 1)*unit
            check(eliminate(h, upper_test)[0] > 0, ("gap upper bound", key))
    print("25 spin blocks, 256 states. Gap lower bounds times 10^8", GAPS)
    print(f"{GAPS[3]} < 10^8 * gap < {GAPS[3]+1}")

    # Bound the distance of each trial vector after normalization to a ground ray.
    for key, (_, v, det) in vectors.items():
        delta = GAPS[sum(key)]*unit
        check((2*abs(det)*10**11)**2 < delta**2*norm2(v), ("angle", key))
    b2, v2, _ = vectors[1, 1]
    b4, v4, _ = vectors[2, 2]
    z = raw_pair(b2, v2, b4, v4)
    d = 8*norm2(v2)*norm2(v4)
    a, b = 1_892_170_491, 1_892_170_493
    check(a*a*d < (z*10**9)**2 < b*b*d, "trial pair amplitude")
    check(2*16*10**9 < 10**11, "error budget")
    print(f"{a-1} < 10^9 * |<g2|B|g4>| < {b+1}")
    print("PASS")


if __name__ == "__main__":
    main()
