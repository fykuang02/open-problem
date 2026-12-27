"""Exact checks for H17. See CERTIFICATE.md for the proofs and scope."""

from fractions import Fraction as Q
from itertools import product
from math import factorial, gcd


def check(condition, *context):
    if not condition:
        raise ArithmeticError(context)


def constants():
    # Largest reciprocal side length. The remaining size bounds are monotone.
    L = 16
    check(2 + Q(L, 4) <= Q(L, 2))
    energy = Q(32 * (L * L + 1) * 2 * (2 * L + 2), L**3)
    check(energy == 128 * (1 + Q(1, L)) * (1 + Q(1, L * L)) <= 137)
    check(137 + 8 * (2 * L + 2) <= 26 * L)
    check(1 - Q(8, 16)**2 == Q(3, 4))

    # Compare constant and linear coefficients separately for all U >= 0.
    for i, H in enumerate((4, Q(1, 2))):
        one = int(i == 0)
        regional = (8 + 26) * one + 2 * H
        check(2 * H <= regional == (42, 1)[i])
        pair = 2 * regional + 4 * one
        check(pair == (88, 2)[i])
        rounded = (90, 3)[i]
        check(pair + 6 * H / Q(L) <= rounded)
        # 4p <= 32 V |q| / pi, L <= V |q| / (2 pi), pi > 3.
        mean = (26, Q(1, 2))[i]
        check((32 * one + Q(rounded, 2)) / 3 <= mean)
        check(4 * (one + mean) == (108, 2)[i])
        check(pair + (4 * 4 + 2 * 16) * one == (136, 2)[i])

    # On [-1,1] the cosh series after its constant term has ratio <=1/12.
    check(Q(1, 2) / (1 - Q(1, 3 * 4)) <= 1)
    # In units tau*h or g*V, gap*z <= loss*(1+z), z = ||FP||^2.
    for gap, loss in ((Q(1, 2), Q(2 * 8, 128)), (Q(1), Q(2 * 4, 32))):
        check(gap > loss and loss / (gap - loss) == Q(1, 3))
    print("W6 (42+U)L+2p, W3 108+2U, F3 136+2U, both tail bounds OK")


def graph(L):
    # Each edge occurs once. The flag marks bonds deleted by opening the torus.
    for y in range(L):
        for x in range(L):
            u = x + L * y
            yield u, (x + 1) % L + L * y, x + 1 == L
            yield u, x + L * ((y + 1) % L), y + 1 == L


def regions():
    L = 4
    V = L * L
    # Internal bonds for every subset, before and after opening the seams.
    counts = []
    for opened in (False, True):
        nbr = [0] * V
        for u, v, seam in graph(L):
            if opened and seam:
                continue
            nbr[u] |= 1 << v
            nbr[v] |= 1 << u
        edges = [0] * (1 << V)
        for R in range(1, 1 << V):
            x = (R & -R).bit_length() - 1
            rest = R ^ (1 << x)
            edges[R] = edges[rest] + (rest & nbr[x]).bit_count()
        counts.append(edges)
    torus, opened = counts
    prefixes = [(1 << j) - 1 for j in range(V + 1)]
    max_cut = 0
    for R in range(1 << V):
        p = torus[-1] - torus[R] - torus[(1 << V) - 1 - R]
        check(2 * R.bit_count() - opened[R] <= p + 2 * L, R)
        for mask in prefixes:
            left = R & mask
            cut = torus[R] - torus[left] - torus[R ^ left]
            max_cut = max(max_cut, cut)
    check(max_cut == 2 * L + 2)
    print("4x4 regions:", 1 << V, "prefix cuts:", (1 << V) * len(prefixes),
          "largest cut:", max_cut)


def paths():
    # Minimize sum (L-|x_j|)_+^2 over all integer paths from x_0>=0 to
    # x_N<=0 with steps of size <=2. A feasible path stays in [-2N,2N].
    count = 0
    for L in (*range(16, 34, 2), 64):
        for N in (L, L + 5):
            weights = [max(L - abs(x), 0)**2 for x in range(-2 * N, 2 * N + 1)]
            inf = (N + 1) * L**2 + 1
            cost = [inf] * (2 * N) + weights[2 * N:]
            for _ in range(N):
                padded = [inf, inf] + cost + [inf, inf]
                cost = [w + min(padded[i:i+5]) for i, w in enumerate(weights)]
            best = min(cost[:2 * N + 1])
            check(L**3 <= 32 * best < 32 * inf, L, N, best)
            count += 1
    print("prefix path families:", count, "OK")


def permute(state, permutation):
    occupied = [p for i, p in enumerate(permutation) if state >> i & 1]
    inv = sum(x > y for i, x in enumerate(occupied) for y in occupied[i+1:])
    return sum(1 << p for p in occupied), (-1)**inv


def hop(state, bonds):
    # Apply minus hopping to one basis vector. Each allowed transfer
    # has the parity of occupied orbitals strictly between the endpoints.
    out = {}
    for i, j in bonds:
        i, j = sorted((i, j))
        if (state >> i ^ state >> j) & 1:
            between = (1 << j) - (1 << (i + 1))
            target = state ^ (1 << i) ^ (1 << j)
            out[target] = -(-1)**((state & between).bit_count())
    return out


def exchange():
    # Mode number = 4*copy + 2*site + spin. W selects endpoints of one bond.
    bonds = [(i, i + 2) for i in (0, 1, 4, 5)]

    def charges(s):
        return [1 - ((s >> (2 * j)) & 3).bit_count() for j in range(4)]

    for W in range(4):
        perm = [i ^ (4 if W >> ((i // 2) % 2) & 1 else 0) for i in range(8)]
        relabeled = [(perm[i], perm[j]) for i, j in bonds]
        swaps = [permute(s, perm) for s in range(256)]
        for s, (t, sign) in enumerate(swaps):
            check(swaps[t] == (s, sign), W, s)
            q, r = charges(s), charges(t)
            diff = sum(q[i] - q[i+2] for i in range(2) if W >> i & 1)
            check(sum(r[2:]) == sum(q[2:]) + diff, W, s)
            check(sum(q) == sum(r) and sum(x*x for x in q) == sum(x*x for x in r))
            before = hop(s, bonds)
            transformed = {swaps[u][0]: sign * swaps[u][1] * a
                           for u, a in before.items()}
            check(transformed == hop(t, relabeled), W, s)
            after = hop(t, bonds)
            cost = sum(abs(transformed.get(u, 0) - after.get(u, 0))
                       for u in transformed.keys() | after.keys())
            check(len(before) <= 4 and cost <= (8 if W in (1, 2) else 0), W, s)
    print("signed two-copy Fock exchanges:", 4 * 256, "OK")


def angles():
    # Coordinates in bases (1, exp(i*pi/3)) or (1,i). A whole root is
    # filled before the next one, with a deterministic tie break.
    hexagon = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]
    square = [(1, 0), (0, 1), (-1, 0), (0, -1)]
    checked = 0
    for roots in (hexagon[::2], square, hexagon):
        m = len(roots)

        def squared(c):
            x = sum(k * u for k, (u, v) in zip(c, roots))
            y = sum(k * v for k, (u, v) in zip(c, roots))
            return x*x + y*y + (x*y if m != 4 else 0)

        order = sorted(range(m), key=lambda j: (min(j, m-j), j))
        for cap in range(1, 5):
            best = [0] * (m * cap + 1)
            for c in product(range(cap + 1), repeat=m):
                best[sum(c)] = max(best[sum(c)], squared(c))
                checked += 1
            greedy = [0] * m
            for n in range(1, m * cap + 1):
                greedy[order[(n-1) // cap]] += 1
                check(best[n] == squared(greedy), m, cap, n)
    print("root occupancy vectors:", checked, "OK")


def angular_cuts():
    # Units of 2*pi/m. Test every threshold, including all sites on ties
    # as candidate inner endpoints, independently of how ties are broken.
    tested = 0
    for L in range(4, 14, 2):
        V = L * L
        edges = list(graph(L))
        for a, b in product(range(-L//2, L//2), repeat=2):
            if a == b == 0:
                continue
            g = gcd(a, b, L)
            m, D = L // g, max(abs(a), abs(b)) // g
            roots = [((a*x + b*y) // g) % m for y in range(L) for x in range(L)]
            check(all(roots.count(j) * m == V for j in range(m)))
            dist = [min(j, m-j) for j in roots]
            check(all(abs(dist[u] - dist[v]) <= D for u, v, _ in edges))
            for t in range(m//2 + 1):
                band = sum(t-D <= z <= t for z in dist)
                check(band * m <= V * (2*D+2) <= 4 * V * D)
                tested += 1
    print("angular boundary thresholds:", tested, "OK")


def nearest(a, b):
    # Both tie choices for the nearest integer to a/b, b positive.
    k, r = divmod(a, b)
    return range(k + int(2*r > b), k + 1 + int(2*r >= b))


def rounding():
    D = 8
    tested = 0
    for V in (16, 36, 64):
        for a in range(-D, D):
            for b in range(a + 1, D + 1):
                for h in range(a*V//D + 1, (b*V+D-1)//D):
                    for n in nearest(h*D - a*V, b-a):
                        if n in (0, V):
                            continue
                        s = V - n
                        lo, hi = max(-n, h-s), min(n, h+s)
                        check(lo <= hi and abs(h*D - b*n - a*s) <= D)
                        for candidate in nearest(b*n, D):
                            k = max(lo, min(candidate, hi))
                            check(abs(k*D-b*n) <= D and abs((h-k)*D-a*s) <= 2*D)
                            check(abs(k) <= n and abs(h-k) <= s)
                            tested += 1
    print("feasible regional roundings:", tested, "OK")


def tails():
    def excess(x, y):
        return max(-x, 0) + max(-y, 0)

    for x, y in product(range(-8, 9), repeat=2):
        check(abs(excess(x+1, y-1) - excess(x, y)) <= 1)
    for b, gamma in product((0, 1, 5, 23), (1, Q(7, 3), 9)):
        entry = Q(1)
        for k in range(1, 33):
            entry *= Q(2*b, 2*gamma*k)
            check(entry == Q(b, gamma)**k / factorial(k))
    print("partition hop and ground-state factorial recurrence OK")


if __name__ == "__main__":
    constants()
    regions()
    paths()
    exchange()
    angles()
    angular_cuts()
    rounding()
    tails()
