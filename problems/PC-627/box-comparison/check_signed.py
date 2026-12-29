"""Finite tests for signed.md. Only built-in Python modules are used."""
from itertools import permutations, product
from math import prod


def require(condition):
    if not condition:
        raise ArithmeticError("inconsistent finite signed comparison")


def finite_row():
    # A length-two torus direction has two parallel bonds. Count both.
    size = (3, 2, 2)
    points = list(product(*(range(i) for i in size)))
    edges = [[points.index(tuple((p[k] + (k == d)) % size[k]
                                 for k in range(3))) for p in points] for d in range(3)]
    axis = [points.index((x, 0, 0)) for x in range(3)]
    other = [points.index((x, 1, 0)) for x in range(3)]
    h = (4, -3, -1)
    z = total = 0
    gram = [[0] * 3 for _ in range(3)]
    mean = [0] * 3
    pair = [[0] * 3 for _ in range(3)]
    mixed = [[0] * 3 for _ in range(3)]
    for spin in product((-1, 1), repeat=len(points)):
        # Relative weights per aligned edge are exp(2K_i).
        w = prod(p ** sum(spin[k] == spin[j] for k, j in enumerate(row))
                 for row, p in zip(edges, (2, 3, 5)))
        e = []
        for x in axis:
            e.append(sum(c * spin[x] * (spin[row[x]] + spin[row.index(x)])
                         for row, c in zip(edges, h)))
        z += w
        total += w * e[0]
        for i in range(3):
            mean[i] += w * e[i]
            for j in range(3):
                gram[i][j] += w * e[i] * e[j]
                xy = spin[axis[i]] * spin[other[j]]
                pair[i][j] += w * xy
                mixed[i][j] += w * xy * e[0]
    require(mean == [total] * 3)
    g = [[z * u - total ** 2 for u in row] for row in gram]
    for i, j in product(range(3), repeat=2):
        require(g[i][j] == g[0][(j - i) % 3])
    require(g[0][0] > abs(g[0][1]) and g[0][0] + 2 * g[0][1] > 0)
    r = [[z * mixed[i][j] - total * pair[i][j] for j in range(3)]
         for i in range(3)]
    values = sum(r, [])
    require(min(values) < 0 < max(values))
    return r


def all_gaps():
    # Six orderings of the labels origin, x and y. Use either gap order.
    v = [(0, 0), (1, 0), (0, 1)]
    for perm in permutations(range(3)):
        a, b, c = (v[i] for i in perm)
        p = tuple(t - s for s, t in zip(a, b))
        q = tuple(t - s for s, t in zip(b, c))
        yield p, q
        yield q, p


def modulation(r):
    # Use a primitive 128th root modulo 65537 for exact cyclic DFT algebra.
    # The spin covariances above are unnormalized integers. The test
    # compares residues, not the sizes or signs of real Fourier coefficients.
    big = 65537
    period, width = 128, 2
    omega = pow(3, (big - 1) // period, big)
    require(pow(omega, period, big) == 1 and pow(omega, period // 2, big) != 1)
    powers = [pow(omega, i, big) for i in range(period)]
    lo1, lo2 = -4, -5
    B1 = range(lo1, lo1 + 8 * width)
    B2 = range(lo2, lo2 + 8 * width)
    # Combine all (a,b,z) directly into a table at offsets (a-z,b-z).
    summands = [(a - z, b - z, r[(a - z) % 3][(b - z) % 3] % big)
                for a, b, z in product(B1, B2, range(width))]
    table = [[0] * period for _ in range(period)]
    for a, b, value in summands:
        table[a % period][b % period] += value
    def line(row):
        nz = [(i, c) for i, c in enumerate(row) if c]
        return [sum(c * powers[(k * i) % period] for i, c in nz) % big
                for k in range(period)]
    first = [line(row) for row in table]
    both = [line(row) for row in zip(*first)]
    def hat(interval):
        return [sum(powers[(-k * x) % period] for x in interval) % big
                for k in range(period)]
    cases = sign_controls = 0
    for (p, q), (u, v) in all_gaps():
        det = p*v - q*u
        require(abs(det) == 1)
        for start, shift in [(0, 0), (1, -1), (-1, 1)]:
            A, B = range(start, start + 2), range(shift, shift + 1)
            shape = [(det*(v*a-q*b), det*(-u*a+p*b)) for a, b in product(A, B)]
            direct = width * sum(r[x % 3][y % 3] for x, y in shape)
            actual = sum(z for a, b, z in summands if p*a+q*b in A and u*a+v*b in B)
            require((actual - direct) % big == 0)
            ha, hb = hat(A), hat(B)
            value = wrong = 0
            for j, hj in enumerate(ha):
                for k, hk in enumerate(hb):
                    m, n = (p*j + u*k) % period, (q*j + v*k) % period
                    value += hj * hk * both[n][m]
                    wrong += hj * hk * both[m][n]
            require((value - direct * period**2) % big == 0)
            sign_controls += (wrong - direct * period**2) % big != 0
            cases += 1
    require(sign_controls >= 8)
    return cases, sign_controls


def tiling():
    # Check the tie convention, independent interval choices, and the gap
    # from any changing pair to all the fixed insertions on an axis.
    from collections import Counter
    total = 0
    for T, L in [(8, 3), (19, 7), (51, 14)]:
        cover = Counter()
        def pieces(zero):
            if zero:
                yield (0,)
            j = 1
            while j <= 2 * T:
                for i in range(8):
                    l = j + (j * i) // 8
                    r = min(2 * T + 1, j + (j * (i+1)) // 8)
                    for start in range(l, r, L):
                        Q = tuple(range(start, min(r, start + L)))
                        require(len(Q) == 1 or min(Q) >= 2*(len(Q)-1)+1)
                        yield Q
                j *= 2
        for a, b, c in permutations(range(3)):
            for A, B in product(pieces(a < b), pieces(b < c)):
                for i, j in product(A, B):
                    t = {a: 0, b: i, c: i + j}
                    cover[t[1] - t[0], t[2] - t[0]] += 1
        require(max(cover.values()) == 1)
        require(max(max(abs(x), abs(y)) for x, y in cover) == 4*T)
        require((2*T, 4*T) in cover)
        for x, y in product(range(-T, T+1), repeat=2):
            require(cover[x, y] == 1)
        total += len(cover)
    return total


if __name__ == "__main__":
    cases, controls = modulation(finite_row())
    print("finite signed DFT tests", cases, "wrong-index rejections", controls)
    print("distinct ordered gap pairs", tiling())
