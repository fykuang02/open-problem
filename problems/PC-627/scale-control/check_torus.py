"""Direct integer spin enumeration for Curvature (1) on a periodic 3 x 3 x 3 cube.

No current identities enter this check. Run python -I -B -OO check_torus.py.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import prod


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


SITES = list(product(range(3), repeat=2))
LAYERS = range(1 << len(SITES))
MASK = len(LAYERS) - 1


def permutation(dx, dy, sx=1, sy=1):
    return [SITES.index(((sx*x + dx) % 3, (sy*y + dy) % 3)) for x, y in SITES]


SYMMETRIES = [permutation(dx, dy, sx, sy)
              for dx, dy in SITES for sx, sy in product((-1, 1), repeat=2)]


def permute(k, perm):
    return sum(((k >> i) & 1) << target for i, target in enumerate(perm))


def representative(k):
    # Apply the same translation, sign changes of coordinates and global spin
    # flip to all three layers. No permutation exchanges unequal directions.
    images = (permute(k, perm) for perm in SYMMETRIES)
    return min(min(t, MASK ^ t) for t in images)


def table():
    first = Counter(representative(k) for k in LAYERS)
    require(len(first) == 18, "first-layer orbits")
    matches = [9-k.bit_count() for k in LAYERS]
    m = [2*k.bit_count()-9 for k in LAYERS]
    x, y = permutation(1, 0), permutation(0, 1)
    ex = [matches[k ^ permute(k, x)] for k in LAYERS]
    ey = [matches[k ^ permute(k, y)] for k in LAYERS]
    counts = defaultdict(lambda: [0, 0])
    for a, size in first.items():
        # All completions of a transform bijectively with the first layer.
        # The three-cycle of layers also permits swapping b,c at fixed a.
        for b in LAYERS:
            i, j = ex[a]+ex[b], ey[a]+ey[b]
            k, mag = matches[a ^ b], m[a]+m[b]
            for c in range(b, len(LAYERS)):
                group = counts[i+ex[c], j+ey[c], k+matches[b ^ c]+matches[a ^ c]]
                weight = size * (1 if b == c else 2)
                group[0] += weight
                group[1] += weight * (mag+m[c])**2
    require(len(counts) == 685, "equal-bond classes")
    require(sum(v[0] for v in counts.values()) == 2**27, "spin count")
    require(sum(v[1] for v in counts.values()) == 27*2**27, "zero-coupling second moment")
    return counts


def verify(counts, ratios):
    # Each orientation has 27 edges. For exp(2K_i)=a/b and n equal-spin
    # edges, the scaled Boltzmann weight is a^n b^(27-n) and E_i=2n-27.
    rows = [(tuple(2*n-27 for n in key), sums,
             prod(a**n * b**(27-n) for n, (a, b) in zip(key, ratios)))
            for key, sums in counts.items()]
    total = sum(sums[0]*w for energy, sums, w in rows)

    def moment(t, *indices):
        # t=0 for no insertion, t=1 for insertion of S^2.
        return Fraction(sum(sums[t]*w*prod(energy[i] for i in indices)
                            for energy, sums, w in rows), total)

    s = moment(1)/27
    axes = range(3)
    grad = [(moment(1, i)-moment(1)*moment(0, i))/27 for i in axes]
    coeff = []
    for i, (a, b) in enumerate(ratios):
        t = Fraction(a-b, a+b)  # tanh K_i
        g = moment(0, i)/27
        require(0 <= t <= g < 1, "bond correlation")
        c = (1+t*t-2*g*t)/(1+t)
        old = 1-g*Fraction(a*a-b*b, a*a+b*b)
        require(c == old*(1+t*t)/(1+t), "coefficient conversion")
        require(c < old if t else c == old, "improved coefficient")
        coeff.append(c)
    require(all(x > 0 for x in grad+coeff), "gradient and coefficients")
    at_zero = all(a == b for a, b in ratios)
    if at_zero:
        require(s == 1 and grad == [2]*3, "independent spins and single edges")
        require(all(moment(0, i) == 0 and moment(0, i, i) == 27 for i in axes),
                "sum of 27 distinct bond products per orientation")
    for i, j in product(axes, repeat=2):
        # The third cumulant of S^2,E_i,E_j divided by the volume.
        h = (moment(1, i, j)-moment(0, i, j)*moment(1)
             - moment(0, i)*moment(1, j)-moment(0, j)*moment(1, i)
             + 2*moment(1)*moment(0, i)*moment(0, j))/27
        if at_zero:
            # At zero coupling only two-step paths without immediate
            # reversal contribute, with both orders of differentiation.
            require(h == (4 if i == j else 8), "two-edge normalization")
        require(h <= 4*s*min(coeff[i]*grad[j], coeff[j]*grad[i]),
                ("mixed derivative bound", ratios, i, j))
    return len(axes)**2


if __name__ == "__main__":
    cases = [((3, 2), (5, 4), (7, 6)), ((41, 40), (21, 20), (16, 15)),
             ((3, 2), (7, 4), (2, 1)), ((7, 2), (9, 8), (3, 1))]
    counts = table()
    verify(counts, ((1, 1),)*3)
    n = sum(verify(counts, ratios) for ratios in cases)
    print(f"Curvature (1): periodic 3x3x3, {2**27} states, {len(counts)} classes, "
          f"{len(cases)} coupling triples, {n} exact derivative bounds")
