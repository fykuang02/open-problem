"""Exact transfer sums for spatial.md (7)-(8) and anisotropic geometry."""
from fractions import Fraction as F
from itertools import product


def need(condition, message):
    if not condition:
        raise ArithmeticError(message)


def torus(J):
    # 24 x 2 x 2, periodic. Both parallel bonds on each short axis count.
    # exp(2 beta)=2, so a satisfied bond of strength J has relative weight 2**J.
    N, n = 24, 3
    states = list(product((-1, 1), repeat=4))
    plane = range(4)
    rows = range(16)
    weight = {}
    for a, x in enumerate(states):
        hits = sum(J[k] * (x[j] == x[j ^ k]) for j in plane for k in (1, 2))
        for b, y in enumerate(states):
            weight[a, b] = 2**(hits + J[0]*sum(x[j] == y[j] for j in plane))

    def moments(*observables):
        # A mark is (energy?, sites). Energy means twice the symmetric
        # bond density. Each mark adds a scalar along a transfer step.
        # Carry all multilinear moments and close the path by a trace.
        count = 1 << len(observables)
        masks = [[m for m in range(count) if not m & (1 << k)]
                 for k in range(len(observables))]
        state = [[[int(a == b)] + [0]*(count-1) for b in rows] for a in rows]
        for z in range(N):
            active = []
            for k, (energy, sites) in enumerate(observables):
                here = [j for j in plane if (z, j) in sites]
                after = [j for j in plane if energy and ((z+1) % N, j) in sites]
                if here or after:
                    active.append((k, energy, here, after))
            later = [[[0]*count for _ in rows] for _ in rows]
            for a, x in enumerate(states):
                for b, y in enumerate(states):
                    terms = []
                    for k, energy, here, after in active:
                        if energy:
                            value = sum(2*J[d]*x[j]*x[j ^ d]
                                        for j in here for d in (1, 2))
                            value += J[0]*sum(x[j]*y[j] for j in here + after)
                        else:
                            value = sum(x[j] for j in here)
                        if value:
                            terms.append((1 << k, masks[k], value))
                    w = weight[a, b]
                    for start in rows:
                        entry = state[start][a]
                        if terms:
                            entry = entry[:]
                            for bit, earlier, val in terms:
                                for mask in earlier:
                                    entry[mask | bit] += val*entry[mask]
                        target = later[start][b]
                        for k, val in enumerate(entry):
                            target[k] += w*val
            state = later
        trace = [sum(state[a][a][k] for a in rows) for k in range(count)]
        return [F(t, trace[0]) for t in trace]

    def cov(m, a, b):
        return m[a | b] - m[a]*m[b]

    def layer(start, end):
        return {(z % N, j) for z in range(start, end+1) for j in plane}

    def reflect(sites):
        return {((2*n-z) % N, j) for z, j in sites}

    zero, U, K = {(0, 0)}, {(5, 1)}, {(10, 2)}
    H, A, B = layer(-1, 1), layer(4, 6), layer(9, 11)
    base = moments((1, zero), (0, U), (0, K))
    exact = cov(base, 1, 6)
    obs = [(1, H), (1, reflect(H)), (0, A), (0, B),
           (0, reflect(A)), (0, reflect(B))]
    m = moments(*obs)
    energy = cov(m, 1, 2)/len(H)**2
    mixed = cov(m, 1, 12)/len(H)
    product_rp = cov(m, 12, 48)
    need(exact > 0 and mixed > exact, "enlarging both spin sets")
    need(m[1] == m[2] and m[12] == m[48], "site reflection")
    need(0 < mixed**2 <= energy*product_rp, "centered reflection")
    need(m[36] == m[24] and m[36]**2 <= m[20]*m[40], "cross pairing")
    need(0 < product_rp <= m[20]*m[40] + m[36]*m[24], "Lebowitz")
    need(mixed**2 <= 2*energy*m[20]*m[40], "combined bound")
    projected = {}
    for r in range(4, 9):
        moments_r = moments((1, zero), (1, layer(r, r)))
        projected[r] = cov(moments_r, 1, 2)
        need(projected[r] > 0, "positive layer covariance")
    by_pairs = 4*sum((3-abs(r-6))*v for r, v in projected.items())
    need(energy*len(H)**2 == by_pairs, "averaged energy normalization")
    need(energy*len(H) < sum(projected.values()), "multiplicity bound")
    return len(projected)


def geometry():
    # Include clipped transverse sides, nonintegral widths and both parities.
    total = clipped = 0
    for xi in ((131, 197, 389), (512, 1001, 101)):
        for ell in ((80, 80, 80), xi, tuple(F(z, 3) for z in xi)):
            for r in (F(1, 2), 1, 2, 4, 8, None):
                for i in range(3):
                    if r is not None and r*ell[i] >= xi[i]:
                        continue
                    m = xi if r is None else tuple(min(r*l, z) for l, z in zip(ell, xi))
                    if r is not None and any(r*l > z for l, z in zip(ell, xi)):
                        clipped += 1
                    n = m[i]//4
                    b = [x//16 for x in m]
                    need(b[i]+1 <= n < m[i]-b[i], "common reflecting plane")
                    for sig in product((-1, 1), repeat=3):
                        for tau in product((-1, 1), repeat=3):
                            h = [j*a for j, a in zip(sig, b)]
                            k = [j*a for j, a in zip(tau, b)]
                            h[i] = 2*n-h[i]
                            diff = [abs(x-y) for x, y in zip(h, k)]
                            d = max(F(z, l) for z, l in zip(diff, xi))
                            D = max(F(z, l) for z, l in zip(diff, ell))
                            need(d <= 1, "outer radius")
                            if r is None:
                                need(d >= F(1, 4), "far annulus")
                            else:
                                need(F(r, 4) <= D <= r, "near annulus")
                            total += 1
    need(clipped > 0, "clipped side untested")
    signs = list(product((-1, 1), repeat=3))
    edges = set()
    for sig in signs:
        for i in range(3):
            j = (i+1) % 3
            target = list(sig)
            target[j] *= -1
            edges.add(tuple(sorted((sig, tuple(target)))))
            need(target[i]*sig[i] == 1 and target[j]*sig[j] == -1,
                 "cyclic product")
    need(len(edges) == 12, "all corner edges")
    directed = 0
    for i in range(3):
        j = (i+1) % 3
        edges = set()
        for a, b in product((-1, 1), repeat=2):
            for choice in (i, j):
                x = (a, b)
                y = (a, -b) if choice == i else (-a, b)
                edges.add(tuple(sorted((x, y))))
                d = int(choice == j)
                need(x[d] == y[d] and x[1-d] == -y[1-d], "ordered product")
                directed += 1
        need(len(edges) == 4, "four-corner graph")
    return total, clipped, directed


def single_product():
    # Classify each absolute coordinate by the two cutoffs h=1 and 6.
    cases = 0
    for absolute in product((0, 1, 6, 7), repeat=3):
        if not any(absolute):
            continue
        hits = 0
        for signs in product((-1, 1), repeat=3):
            point = tuple(a*b for a, b in zip(absolute, signs))
            hits += max(point) >= 1 and sum(u <= 6 for u in point) >= 2
        need(hits >= 3, "w-law sign bound")
        if min(absolute) >= 1 and max(absolute) <= 6:
            need(hits == 7, "p-law sign bound")
        cases += 1
    need(F(97, 100)*F(7, 8)-F(6, 400) > F(4, 5), "p probability")
    need(F(98, 100)*F(3, 8) > F(1, 3), "w probability")
    intervals = [(4*i+3, 4*i+6) for i in range(1, 61)]
    need(all(a[1] < b[0] for a, b in zip(intervals, intervals[1:])),
         "disjoint deleted intervals")
    need(F(4, 5)+F(1, 3)-1-F(6, len(intervals)) == F(1, 30),
         "retained joint mass")
    return cases


if __name__ == "__main__":
    for j in ((1, 2, 3), (2, 1, 1)):
        print("96-site torus", j, "reflected layers", torus(j))
    print("Geometry cases, clipped sectors, directed edges", geometry())
    print("Single-product sign classes", single_product(), "| PASS")
