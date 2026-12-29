"""Independent cell check with spin-separated modes and characteristic polynomials."""
from itertools import combinations, product

SCALE = 10**13
U = 26_347_039_778_000
BOUNDS = {2: -35_483_922_951_465, 4: -25_612_745_572_427}
GAP = (453551003, 204195116, 154839229, 1954657, 20242653,
       166713281, 329517247, 698470988, 1112585499)
# Number the square cyclically. The first and third bonds are horizontal.
BONDS = [(0, 1, 1), (1, 2, -1), (2, 3, 1), (3, 0, -1)]


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def matrix(a, b):
    # Basis up modes first, then down modes. Entries in each tuple are sorted.
    basis = list(product(combinations(range(4), a), combinations(range(4), b)))
    ids = {z: k for k, z in enumerate(basis)}
    rows = []
    for i, z in enumerate(basis):
        row = {i: U * len(set(z[0]).intersection(z[1]))}
        for x, y, _ in BONDS:
            for spin in (0, 1):
                p = z[spin]
                if (x in p) == (y in p):
                    continue
                new = list(z)
                new[spin] = tuple(sorted(set(p) ^ {x, y}))
                crosses = sum(min(x, y) < j < max(x, y) for j in p)
                row[ids[tuple(new)]] = -SCALE * (-1)**crosses
        rows.append(row)
    require(all(rows[j].get(i, 0) == c for i, r in enumerate(rows)
                for j, c in r.items()), "symmetric hopping")
    return basis, rows


def characteristic(h):
    # Faddeev-LeVerrier, high degree first.
    n = len(h)
    coeff = [1]
    b = [[int(i == j) for j in range(n)] for i in range(n)]
    for k in range(1, n + 1):
        b = [[sum(x*b[j][l] for j, x in row.items()) for l in range(n)]
             for row in h]
        q, r = divmod(-sum(b[i][i] for i in range(n)), k)
        require(not r, "integer Newton coefficient")
        coeff.append(q)
        for i in range(n):
            b[i][i] += q
    require(not any(any(row) for row in b), "Cayley-Hamilton")
    return coeff


def less(poly, t):
    # Transform p(t-x) by Horner. Real roots imply exactness of sign variation.
    ascending = [1]
    for c in poly[1:]:
        ascending = [u*t - v for u, v in zip(ascending + [0], [0] + ascending)]
        ascending[0] += c
    require(ascending[0] != 0, "threshold root")
    pos = [x > 0 for x in ascending if x]
    return sum(i != j for i, j in zip(pos, pos[1:]))


def mv(h, x):
    return [sum(v*x[j] for j, v in row.items()) for row in h]


def square(v):
    return sum(x*x for x in v)


def ray(h, poly, charge):
    # Apply the polynomial quotient (p(x)-p(t))/(x-t) to a basis vector.
    t = BOUNDS[charge]
    quotient = [1]
    for c in poly[1:-1]:
        quotient.append(c + t*quotient[-1])
    for j in range(len(h)):
        x = [int(k == j) for k in range(len(h))]
        for c in quotient[1:]:
            x = mv(h, x)
            x[j] += c
        residual = [b-t*a for a, b in zip(x, mv(h, x))]
        if 4*10**22*square(residual) < (GAP[charge]*10**5)**2*square(x):
            return x
    raise ArithmeticError("ray")


def pair(left, right):
    # Ordered singlet reduces by CAR to twice c_up c_down on directed bonds.
    v, w = left, right
    z = 0
    for (up, dn), value in w.items():
        for x, y, sign in BONDS:
            for i, j in ((x, y), (y, x)):
                if i in up and j in dn:
                    out = tuple(k for k in up if k != i), tuple(k for k in dn if k != j)
                    parity = len(up) + up.index(i) + dn.index(j)
                    z += 2 * sign * (-1)**parity * value * v[out]
    denominator = 8*square(v.values())*square(w.values())
    require(1892170491**2*denominator < z*z*10**18 < 1892170493**2*denominator,
            "singlet amplitude")


def main():
    require(U*5_000_000_000 == SCALE*13_173_519_889, "U")
    nstates = 0
    rays = {}
    ml, mh = BOUNDS[4]-BOUNDS[2]-1, BOUNDS[4]-BOUNDS[2]+1
    el, eh = 2*BOUNDS[2]-BOUNDS[4]-1, 2*BOUNDS[2]-BOUNDS[4]+2
    for a, b in product(range(5), repeat=2):
        n = a + b
        basis, h = matrix(a, b)
        nstates += len(h)
        p = characteristic(h)
        special = a == b and n in BOUNDS
        require(less(p, eh+(n*mh+1)//2+GAP[n]*100000) == int(special),
                ("gap", a, b))
        if special:
            require([less(p, BOUNDS[n]+d) for d in (0, 1)] == [0, 1], n)
            rays[n] = dict(zip(basis, ray(h, p, n)))
        if n == 3 and a in (1, 2):
            require(less(p, el+(n*ml)//2+(GAP[3]+1)*100000) > 0, "upper gap")
    require(nstates == 256 and min(GAP) == GAP[3], "basis or gap")
    pair(rays[2], rays[4])
    print("PASS: 25 real-rooted characteristic polynomials, 256 states.")
    print("PASS: ground rays, all charge thresholds and spin-separated singlet.")


if __name__ == "__main__":
    main()
