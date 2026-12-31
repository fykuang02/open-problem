"""Small exact tests for the stopped exploration and the Peierls estimates."""
import itertools
from fractions import Fraction as F
from collections import defaultdict


def require(condition):
    if not condition:
        raise ArithmeticError("check failed")


def constants():
    for z in [144 * F(3, 8)**12, 2 * 144 * F(3, 8)**12]:
        require(54 * z**6 * (6 - 5*z) / (1-z)**2 < F(1, 400000))
    require((1+F(1, 14))**3 - 1 <= F(1, 4))
    require(F(2, 5*14)**3 > F(1, 100000))
    require(F(8, 3)**6 > 144)


def faces():
    # b >= (1-1/sqrt(2)) sqrt(v) iff v <= (6+4sqrt(2)) b^2.
    for mask in range(1 << 16):
        v = mask.bit_count()
        if v > 8:
            continue
        b = ((mask ^ (mask >> 4)) & 0xfff).bit_count()
        b += ((mask ^ (mask >> 1)) & 0x7777).bit_count()
        require(max(v-6*b*b, 0)**2 <= 32*b**4)


def test_box(size, left):
    vertices = list(itertools.product(*(range(m) for m in size)))
    n = len(vertices)
    full = (1 << n) - 1
    adj = [0] * n
    boundary = []
    internal = []
    for i, x in enumerate(vertices):
        for j, d in itertools.product(range(3), (-1, 1)):
            y = list(x)
            y[j] += d
            if tuple(y) in vertices:
                k = vertices.index(tuple(y))
                adj[i] |= 1 << k
                if i < k:
                    internal.append((i, k))
            else:
                plus = y[0] == -1 if left else (-1 in y)
                boundary.append((i, int(plus)))
    # In corner test, choose plus on all three lower faces.
    pos = sum(1 << i for i in set(i for i, s in boundary if s))
    neg = sum(1 << i for i in set(i for i, s in boundary if not s))
    def near(mask):
        out = 0
        while mask:
            b = mask & -mask
            out |= adj[b.bit_length()-1]
            mask -= b
        return out

    def flood(seed, allowed):
        reached = seed & allowed
        while True:
            new = (reached | near(reached)) & allowed
            if new == reached:
                return reached
            reached = new

    # e^(2 beta) = 2^18. Constant pin-pin factors cancel.
    lam = 1 << 18
    def score(s):
        return sum(((s >> i) ^ (s >> k)) & 1 == 0 for i, k in internal) + sum(
            (s >> i) & 1 == t for i, t in boundary)

    target = 1 << (n-1)
    outer = sum(1 << i for i, x in enumerate(vertices) if x[0] < size[0]-1)
    groups = defaultdict(list)
    holes = 0
    for s in range(1 << n):
        c = flood(pos, s)
        m = flood(neg, full ^ c)
        p = full ^ m
        require(flood(pos, p) == p and not (p & flood(neg, full ^ s)))
        require(not (near(m) & p & ~c) and not (near(p) & m & s))
        holes += int(p != c)
        if not left:
            continue
        reached = flood(pos, s & outer)
        seen = (pos | near(reached)) & outer
        require(reached == s & seen)
        groups[seen, reached].append((s, int(bool(c & target))))
    if not left:
        require(holes > 0)
        print("corner", size, "nontrivial fillings", holes)
        return
    strict = 0
    for (seen, reached), group in groups.items():
        free = full ^ seen
        require(len(group) == 2**free.bit_count())
        require(not (free & pos))
        exits = near(reached) & free
        b = sum((adj[i] & free).bit_count() for i in range(n) if reached >> i & 1)
        total = [0, 0]
        event = [0, 0]
        for s, attached in group:
            a = bool(flood(target, s & free) & exits)
            # Here the existence of the last exposed point also suffices.
            require(a == bool(attached))
            for k, config in enumerate([s, s & free]):
                value = lam ** score(config)
                total[k] += value
                event[k] += value*a
        require(event[0]*total[1] <= lam**(2*b)*event[1]*total[0])
        strict += event[0]*total[1] > event[1]*total[0]
    require(strict > 0)
    print("left", size, "histories", len(groups), "strict comparisons", strict)


if __name__ == "__main__":
    constants()
    faces()
    print("constants and 4 by 4 face masks passed")
    test_box((2, 2, 2), False)
    test_box((3, 2, 2), True)
    test_box((4, 2, 2), True)
