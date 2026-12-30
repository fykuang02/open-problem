"""Exact signed spectral majorants on class functions of SU(3)."""

from fractions import Fraction as Q

# 1000*t, ceil(10^6*upper eigenvalue) for +A/6 and -A/6.
# Candidates only. Each row is proved below by integer elimination.
ROWS = [
    (25, 670645, 283035),
    (30, 642976, 267535),
    (35, 618132, 254417),
    (40, 595521, 243186),
    (45, 574735, 233444),
    (50, 555477, 224877),
    (55, 537524, 217247),
    (60, 520703, 210372),
    (61, 517462, 209076),
    (65, 504875, 204117),
    (70, 489929, 198376),
    (75, 475773, 193070),
    (80, 462330, 188137),
    (90, 437330, 179200),
    (100, 414512, 171271),
    (110, 393559, 164149),
    (120, 374227, 157691),
    (135, 347850, 149022),
    (150, 324176, 141350),
    (163, 305541, 135362),
    (175, 289707, 130298),
    (190, 271558, 124502),
    (210, 249859, 117562),
    (230, 230643, 111374),
    (250, 213575, 105818),
    (280, 191398, 98461),
    (310, 172654, 92065),
    (350, 151951, 84727),
    (400, 131399, 77044),
]


def step(i, j):
    return [
        (x, y)
        for x, y in (
            (i + 1, j),
            (i - 1, j + 1),
            (i, j - 1),
            (i, j + 1),
            (i + 1, j - 1),
            (i - 1, j),
        )
        if min(x, y) >= 0
    ]


def check():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    labels = [(i, n - i) for n in range(10) for i in range(n + 1)]
    for t, plus, minus in ROWS:
        for sign, cap in ((1, plus), (-1, minus)):
            assert t > 0 and cap + 35000 * t >= 10**6
            # Multiply the quadratic form by 6*10^6.
            a = []
            for i, j in labels:
                nbr = step(i, j)
                row = [-sign * 10**6 * (v in nbr) for v in labels]
                c = i * i + i * j + j * j + 3 * (i + j)
                row[len(a)] = (
                    6 * cap + 2000 * t * c - 10**6 * sum(v not in labels for v in nbr)
                )
                a.append(row)
            assert a == list(map(list, zip(*a)))
            prev = 1
            for k in range(len(a)):
                pivot = a[k][k]
                assert pivot > 0, (t, sign, k)
                for i in range(k + 1, len(a)):
                    for j in range(i, len(a)):
                        n = pivot * a[i][j] - a[k][i] * a[k][j]
                        a[i][j], rem = divmod(n, prev)
                        assert rem == 0
                prev = pivot
    print(
        f"Signed spectral bounds: {2*len(ROWS)} matrices of size {len(labels)}, all pivots positive"
    )


def price(energy, sign):
    """Upper price for sign times the real normalized trace, rounded up to ppm."""
    assert sign in (-1, 1)
    fallback = 10**6 if sign == 1 else 500000
    if energy is None:
        return fallback
    a, b = energy.numerator, energy.denominator
    return min(
        fallback,
        min(
            row[1 if sign == 1 else 2] + (1000 * row[0] * a + b - 1) // b
            for row in ROWS
        ),
    )


def deleted_cap():
    # All four links of the maximal face, then the eight-link overlap.
    m = min(Q(p, 10**6) / (1 - Q(9 * t, 2000)) for t, p, _ in ROWS if 9 * t < 2000)
    e = 2 * (5562 * m + 210) / 6084
    v = Q(price(e, 1), 10**6)
    print("Deleted model upper prices for plaquette and overlap:", m, v)
    assert m < Q(".714") and v < Q(".5301")
    return v


if __name__ == "__main__":
    check()
    deleted_cap()
