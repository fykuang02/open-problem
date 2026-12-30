"""Two additional one-link squares and one reweighted product bound."""

from fractions import Fraction as Q
from spectrum import price

# Selected numerators in Huang's unmodified signed residual, in the order
# P, bent loop, rectangle, two transverse pairs, two opposite pairs,
# absolute square, double winding, absolute square times rectangle.
ORIGINAL_WORDS = {
    "0145": 5119778608475310318678,
    "012465": -1348185126582272130652,
    "001445": -321817942988480736190,
    "0145|0246@0,0,-1,0": -1088428174264811544220,
    "0145|0246@0,0,0,0": -1021782673684805810884,
    "0145|0145@-1,0,0,0": -265858858731499936064,
    "0145|0541@-1,1,0,0": -245777739093823383100,
    "0145|0541@0,1,0,0": -264115448063942210360,
    "01450145": -83576442230637250848,
    "0145|0541|223667@0,1,0,0@0,0,-1,-1": 4438061220672546987268,
}


def square_cap():
    # Multiplication by |tr(U)/3|^2. Two steps with multiplicity, even
    # when the intermediate label lies outside the retained triangle.
    labels = [(i, n - i) for n in range(10) for i in range(n + 1)]
    a = []
    for i, j in labels:
        out = []
        for u, v in ((i + 1, j), (i - 1, j + 1), (i, j - 1)):
            if min(u, v) < 0:
                continue
            out.extend(
                z for z in [(u, v + 1), (u + 1, v - 1), (u - 1, v)] if min(z) >= 0
            )
        assert len(out) <= 9
        row = [-(10**6) * out.count(z) for z in labels]
        row[len(a)] += (
            9 * 274586
            + 3 * 80000 * (i * i + j * j + i * j + 3 * i + 3 * j)
            - 10**6 * sum(z not in labels for z in out)
        )
        a.append(row)
    assert a == list(map(list, zip(*a))) and 274586 + 80000 * 35 >= 10**6
    prev = 1
    for k in range(len(a)):
        p = a[k][k]
        assert p > 0
        for i in range(k + 1, len(a)):
            for j in range(i, len(a)):
                a[i][j], rem = divmod(p * a[i][j] - a[k][i] * a[k][j], prev)
                assert rem == 0
        prev = p
    return Q(".274586") + Q(".080") * Q(9, 2) * Q(".66")


def strengthen(bound, group, scale):
    def term(key, coeff):
        if coeff == 0:
            return 0
        b = group(key)
        e = None if b < 0 else Q(b, 1000)
        return abs(coeff) * price(e, 1 if coeff > 0 else -1) / 10**6

    r = [Q(n, scale) for n in ORIGINAL_WORDS.values()]
    constant = bound - sum(term(k, c) for k, c in zip(ORIGINAL_WORDS, r))
    # Add two nonnegative quadratic forms. The tangent location is fixed.
    h, a, b = Q(".659"), Q(".0000087"), Q(".0000132")
    constant += a * (1 + 6 * h * h) + b * 6 * h * h
    r[0] += -12 * h * (a + b) + b / 3
    r[1] += 4 * a
    r[2] += a
    r[3] += 2 * b
    r[4] += 2 * b
    for i in (5, 6, 7):
        r[i] += b / 2
    r[8] += b / 6
    assert r[0] < 1 and r[-1] > 0
    constant += sum(term(k, c) for k, c in list(zip(ORIGINAL_WORDS, r))[1:-1])
    weighted = square_cap() * price(Q(8, 3), 1) / 10**6
    print("Weighted product cap:", weighted, float(weighted))
    result = (constant + r[-1] * weighted) / (1 - r[0])
    print("After two extra squares and product:", result, float(result))
    assert result < bound
    return result
