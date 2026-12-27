"""Three open 2x2 boxes at U=8. Check (W2) in number-mixed ensembles.

The mode order is by box, then spin, then site in row-major order.
The 0--2 transfer crosses all modes of box 1. The 1--2 seam meets it
at a corner of box 2. All operations are exact (Python 3.10 or later).
"""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product


def dot(a, b):
    return sum(x * b.get(key, 0) for key, x in a.items())


def apply(vec, bonds, shift=None):
    """Apply hopping and, if requested, 8*double - mu*N - energy."""
    out = defaultdict(int)
    for x, val in vec.items():
        if shift is not None:
            mu, energy = shift
            double = (x & (x >> 4) & 0x0F0F0F).bit_count()
            out[x] += val * (8*double - mu*x.bit_count() - energy)
        for i, j, weight in bonds:
            if ((x >> i) ^ (x >> j)) & 1:
                # Exactly one end is occupied. The CAR sign counts
                # the occupied modes strictly between the two ends.
                lo, hi = sorted((i, j))
                between = (x >> (lo+1)) & ((1 << (hi-lo-1)) - 1)
                y = x ^ (1 << i) ^ (1 << j)
                out[y] -= (-1)**between.bit_count() * weight * val
    return {x: val for x, val in out.items() if val}


def box(k):
    return [(8*k+s+i, 8*k+s+j, 1) for s in (0, 4)
            for i, j in ((0, 1), (0, 2), (1, 3), (2, 3))]


def seam(k, weights):
    # Box 0 is above box 2, box 1 is to its left.
    pairs = ((2, 0), (3, 1)) if k == 0 else ((1, 0), (3, 2))
    return [(8*k+s+i, 16+s+j, w) for s in (0, 4)
            for (i, j), w in zip(pairs, weights)]


def check(hole):
    # Equal mixture of vacuum and the two spin states of the uniform
    # one-particle orbital, or its particle-hole image. For a hole the
    # checkerboard sign multiplies the sign for removing a filled mode.
    mu, energy, base = (10, -48, 255) if hole else (-2, 0, 0)
    states = [{base: 1}]
    for s in (0, 4):
        states.append({base ^ (1 << (s+i)): (-1)**(i.bit_count()+i) if hole else 1
                       for i in range(4)})
    for v in states:
        if apply(v, box(0), (mu, energy)):
            raise ArithmeticError("one-box grand eigenvalue")

    weights = (Q(3, 2), 1)
    local = box(0) + box(1) + box(2)
    f = g = d = xx = xy = xz = Q(0)
    for a, b, c in product(states, repeat=3):
        v = {x | (y << 8) | (z << 16): a[x]*b[y]*c[z] for x, y, z in product(a, b, c)}
        p = Q(1, 27*dot(v, v))
        w = apply(v, seam(0, (1, 1)))
        r = apply(v, seam(0, weights))
        other = apply(v, seam(1, weights))
        hr = apply(r, local, (mu, 3*energy))
        f += p*dot(r, r)
        g += p*dot(w, r)
        d += p*dot(r, hr)
        xx += p*dot(other, r)
        xy += p*dot(other, w)
        xz += p*dot(other, hr)

    # For either ensemble p_i=1/12 or 11/12, P_01=v_i=1/12,
    # D_ii=5/72 and h_i=1/18. The three (W2) values follow directly.
    if (f, g, d) != (Q(131, 144), Q(25, 36), Q(17, 9)):
        raise ArithmeticError(("seam moments", f, g, d))
    if (xx, xy, xz) != (0, 0, 0):
        raise ArithmeticError(("distinct seams", xx, xy, xz))
    print("PASS three boxes, mu", mu, "f", f, "g", g, "d", d, "cross", xx, xy, xz)


if __name__ == "__main__":
    check(False)
    check(True)
