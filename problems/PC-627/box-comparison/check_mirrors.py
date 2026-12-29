"""Exact integer checks of mirrors.md. No numerical critical inputs."""
from itertools import product
from fractions import Fraction


def require(condition):
    if not condition:
        raise ArithmeticError("mirror regression")


def parity(mask):
    return 1 - 2 * (mask.bit_count() % 2)


def check_psd(matrix):
    a = [list(map(Fraction, row)) for row in matrix]
    while a:
        d = a[-1][-1]
        require(d >= 0)
        if d == 0:
            require(not any(a[-1]))
            a = [row[:-1] for row in a[:-1]]
        else:
            a = [[v - row[-1]*t/d for v, t in zip(row[:-1], a[-1][:-1])]
                 for row in a[:-1]]


def spin_rows(half, ratio, coeff):
    """Sum all spins in a box of three layers by two independent side sums.

    ratio contains exp(2 K_i), all integers. coeff multiplies BOTH orientations.
    Walsh coefficients give spin moments indexed by the parity of labels.
    """
    sites = list(product(*(range(-v, v + 1) for v in half)))
    plane = [x[:-1] for x in sites if x[-1] == 0]
    origin = (0,) * len(half)
    root = 1 << plane.index(origin[:-1])
    offsets = [1 << i for i in range(len(plane))]
    labels = {x: (x[-1], 1 << plane.index(x[:-1])) for x in sites}
    edge, central = [], []
    for i, u in enumerate(plane):
        for j, v in enumerate(plane):
            if j <= i or sum(abs(a-b) for a, b in zip(u, v)) != 1:
                continue
            axis = next(k for k in range(len(u)) if u[k] != v[k])
            mask = (1 << i) ^ (1 << j)
            edge.append((mask, ratio[axis]))
            if mask & root:
                central.append((mask, coeff[axis]))
    width = 1 << len(plane)
    weights = []
    for t in range(width):
        w = 1
        for mask, k in edge:
            if parity(mask & t) == 1:
                w *= k
        weights.append(w)
    pairs = []
    for i, x in enumerate(sites):
        for y in sites[i:]:
            masks = [0, 0, 0]
            for z in (x, y):
                layer, bit = labels[z]
                masks[layer] ^= bit
            pairs.append((x, y, *masks))
    raw = {(x, y): [0, 0] for x, y, *_ in pairs}
    cross = [ratio[-1]**(len(plane)-j.bit_count()) for j in range(width)]
    for middle, w in enumerate(weights):
        f = [outer * cross[t ^ middle] for t, outer in enumerate(weights)]
        for bit in offsets:
            for i in range(width):
                if i & bit:
                    continue
                j = i ^ bit
                f[i], f[j] = f[i]+f[j], f[i]-f[j]
        ez = sum(c * parity(m & middle) for m, c in central)
        en = coeff[-1] * parity(middle & root)
        for x, y, mid, hi, lo in pairs:
            mult = w * parity(middle & mid)
            base = mult * f[hi] * f[lo]
            row = raw[x, y]
            row[0] += base
            row[1] += ez * base + en * mult * (
                f[hi ^ root] * f[lo] + f[hi] * f[lo ^ root])
    z, e = raw[origin, origin]
    g, r = {}, {}
    for (x, y), (a, b) in raw.items():
        g[x, y] = g[y, x] = a
        r[x, y] = r[y, x] = z * b - a * e
        require(0 < a <= z and z*b >= a*e)
        if x == y:
            require((a, b) == (z, e))
    return sites, origin, z, g, r


def verify(half, ratio, coeff):
    pts, o, z, g, r = spin_rows(half, ratio, coeff)
    def neg(x):
        return tuple(-t for t in x)
    def pos(x):
        return tuple(map(abs, x))
    def D(x):
        v = 1
        for t in x:
            v *= abs(t) + 1
        return v
    same = strict = boundary = 0
    for i in range(len(half)):
        def flip(x):
            return x[:i] + (-x[i],) + x[i+1:]
        for x, y in product(pts, repeat=2):
            if x[i] <= 0 or y[i] < 0:
                continue
            gap = g[x, y] - g[x, flip(y)]
            den = z - g[x, flip(x)]
            diff = r[x, flip(y)] - r[x, y]
            require(den > 0 and gap >= 0 and den*diff >= gap*r[x, flip(x)])
            require(diff**2 <= r[x, flip(x)]*r[y, flip(y)])
            require(gap**2*r[x, flip(x)] <= den**2*r[y, flip(y)])
            if gap > 0:
                require(gap**2*r[y, flip(y)] <=
                        (z - g[y, flip(y)])**2*r[x, flip(x)])
            if x == y:
                require(gap == den and diff == r[x, flip(x)])
            same += 1
            strict += den*diff > gap*r[x, flip(x)]
            if y[i] == 0:
                require(gap == diff == 0)
                boundary += 1
    require(strict > 0 and boundary > 0)
    checked = 0
    for signs in product((-1, 1), repeat=len(half)):
        if min(signs) == 1:
            continue
        flip_map = {x: tuple(a*t for a, t in zip(signs, x)) for x in pts}
        matrix = [[r[x, flip_map[y]] - r[x, y] for y in pts] for x in pts]
        require(matrix == list(map(list, zip(*matrix))))
        check_psd(matrix)
        checked += 1
    s = sum(g[o, y] for y in pts)
    orthant = [x for x in pts if pos(x) == x]
    triangle = low = 0
    for a, b in product(pts, repeat=2):
        u, v = pos(a), neg(pos(b))
        require(r[u, neg(v)] <= r[a, b] <= r[u, v])
        if 4*r[a, b] < r[u, v]:
            require(4*r[u, neg(u)]*g[o, v] >= r[u, v]*g[o, u])
            low += 1
    for u, y, x in product(orthant, repeat=3):
        v = neg(y)
        require(D(u)*g[o, u] <= s)
        require(D(u)*r[u, neg(u)]*g[o, x] <= 4*s*r[x, neg(u)])
        require(D(u)*D(v)*r[u, v]*g[o, x] <=
                2*s*(D(u)*r[x, neg(u)] + D(v)*r[x, v]))
        triangle += 1
    require(low > 0)
    print("sides", tuple(2*t+1 for t in half), "coeff", coeff,
          "reflection tests", same, "strict", strict, "on plane", boundary,
          "sign tests", len(pts)**2, "triangle", triangle, "diagonal", low,
          "PSD matrices", checked)


if __name__ == "__main__":
    verify((2, 1), (3, 2), (1, 0))
    verify((2, 1), (3, 2), (0, 1))
    verify((1, 1, 1), (2, 3, 4), (5, 7, 2))
