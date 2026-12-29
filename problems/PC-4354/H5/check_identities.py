"""Exact free-algebra checks for the two-channel cancellations in TOWER.md.

Words use G = g(D) and D = sum_b X_b^* X_b / (m V) for the chosen sign.
Only DG=GD is imposed in the first and third calculations. A separate
one-block calculation checks the cancellation of opposite signs.
"""
from collections import Counter
from itertools import product


def reduce_word(word):
    while "GD" in word:
        word = word.replace("GD", "DG")
    return word


def poly(*pairs):
    result = Counter()
    for z, w in pairs:
        result[reduce_word(w)] += z
    return {w: z for w, z in result.items() if z}


def combine(*terms):
    return poly(*((coef*z, word) for coef, v in terms for word, z in v.items()))


def mul(*terms):
    out = {"": 1}
    for other in terms:
        out = poly(*((a*b, u+v) for u, a in out.items() for v, b in other.items()))
    return out


def comm(a, b):
    return combine((1, mul(a, b)), (-1, mul(b, a)))


def require(p, q):
    if p != q:
        raise ArithmeticError((p, q))


def main():
    d, g, o, w, x, y = ({letter: 1} for letter in "DGOWXY")
    # W = sum X_b^* O X_b / (mV). Both sides multiplied by 2.
    lhs = combine((2, mul(g, w, g)), (-1, mul(d, g, g, o)), (-1, mul(o, d, g, g)))
    two_lambda = combine((2, w), (-1, mul(d, o)), (-1, mul(o, d)))
    rhs = combine((1, mul(g, two_lambda, g)), (1, comm(mul(d, g), comm(o, g))))
    require(lhs, rhs)

    # One summand, X = raising and Y = lowering. Common 2mV cleared.
    def first(a, b):
        return combine((1, mul(b, comm(o, a))), (1, mul(comm(b, o), a)))

    require(combine((1, first(x, y)), (1, first(y, x))),
            combine((1, comm(y, comm(o, x))), (1, comm(x, comm(o, y)))))

    # Before taking the input expectation, subtract T(1)O.
    drift = combine((1, mul(g, w, g)), (-1, mul(d, g, g, o)))
    require(drift, combine((1, mul(g, combine((1, w), (-1, mul(d, o))), g)),
                           (1, mul(g, d, comm(o, g)))))
    print("PASS: filter remainder, opposite signs, next-step drift.")

    # Discrete geometry regressions. Equal row/column sets use label 0
    # for the vacuum, 1 for g2, 2 for g4.
    for width in (3, 17):
        side = 2 * width + 1
        pattern = {(i, j): 0 if max(i, j) < width else 1 if i < width else 2
                   for i, j in product(range(side), repeat=2) if min(i, j) < width}
        require(len(pattern), 2*width*side - width**2)
        require(2*sum(pattern.values()), 3*len(pattern) - 3*width**2)
        least = len(pattern)
        for r, t in product(range(side), repeat=2):
            if r or t:
                mismatch = sum(pattern.get(((i+r) % side, (j+t) % side), z) != z
                               for (i, j), z in pattern.items())
                least = min(least, mismatch)
        if least < width:
            raise ArithmeticError("marker overlap")
        print(f"PASS: {width} rows/columns, side {side}, all {side**2-1} nontrivial shifts.")


if __name__ == "__main__":
    main()
