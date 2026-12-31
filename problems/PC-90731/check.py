# Pairs denote a+b*w with w^2=-1-w.
def mul(z, u):
    a, b = z
    c, d = u
    return a * c - b * d, a * d + b * c - b * d


def sub(z, u):
    return z[0] - u[0], z[1] - u[1]


def conj(z):
    return z[0] - z[1], -z[1]


w = [(1, 0), (0, 1), (-1, -1)]


def phase(x, y):
    return w[(y - x) % 3]


for L in (6, 12, 18, 24):
    for x in range(L):
        for y in range(L):
            a = phase(x, y)
            for i, j in ((1, 0), (0, 1), (-1, 1)):
                b = phase((x + i) % L, (y + j) % L)
                v = sub(a, b)
                assert mul(v, conj(v)) == (3, 0)
                # 2*N^2 times the double commutator in the exchange block
                assert mul(sub(b, a), conj(v)) == (-3, 0)
            for s in (-1, 0, 1):
                for r in (-1, 0, 1):
                    assert (
                        w[((s - r) * (y - x)) % 3] == w[((s - r) * ((y - x) % 3)) % 3]
                    )
    # A distant row carries all three characters.
    assert set(phase(i, L // 2) for i in range(3)) == set(w)
    assert L // 2 - 1 >= L / 8
    print("side", L, "checked bonds", 3 * L * L)
