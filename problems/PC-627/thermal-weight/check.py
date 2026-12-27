"""Small exact regressions. No limiting quantity is estimated here."""
from fractions import Fraction as Q
from itertools import product
from math import prod


def need(ok, where):
    if not ok:
        raise ArithmeticError(where)


def psd(mat, where):
    """Exact symmetric elimination, including singular pivots."""
    n = len(mat)
    c = [row[:] for row in mat]
    for i in range(n):
        for j in range(n):
            need(c[i][j] == c[j][i], "symmetry " + where)
    for i in range(n):
        pivot = c[i][i]
        need(pivot >= 0, "negative pivot " + where)
        if not pivot:
            need(not any(c[i][i:]), "nonzero null row " + where)
            continue
        for j in range(i + 1, n):
            t = c[j][i] / pivot
            for k in range(i + 1, n):
                c[j][k] -= t * c[i][k]


class Graph:
    """Edges have rational exp(2K), stored as a numerator and denominator."""

    def __init__(self, n, edges):
        self.n = n
        self.I = range(n)
        self.mom = {}
        # Global flip fixes the first spin. All queried monomials are even.
        configs = []
        for tail in product((1, -1), repeat=n - 1):
            z = (1,) + tail
            w = prod(a if z[i] == z[j] else b for i, j, a, b in edges)
            configs.append((z, w))
        self.total = sum(w for z, w in configs)
        self.configs = configs
        self.G = [[self.avg(i, j) for j in self.I] for i in self.I]
        self.s = list(map(sum, self.G))

    def avg(self, *sites):
        odd = set()
        for site in sites:
            odd.symmetric_difference_update([site])
        key = tuple(sorted(odd))
        if key not in self.mom:
            need(len(key) % 2 == 0, "odd monomial")
            self.mom[key] = Q(sum(w * prod(z[i] for i in key)
                                  for z, w in self.configs), self.total)
        return self.mom[key]

    def law(self, a, b):
        I, G, s = self.I, self.G, self.s
        R = [[self.avg(a, b, u, v) - G[a][b] * G[u][v]
              for v in I] for u in I]
        H = sum(map(sum, R))
        A = H / (2 * s[a] * s[b])
        need(0 < A <= 1, "root mass")
        D = [[v / H for v in row] for row in R]
        p = [v / s[a] for v in G[a]]
        q = list(map(sum, D))
        r = [2 * q[u] - p[u] for u in I]
        need(sum(r) == 1 and min(r) >= 0, "auxiliary law")
        F = [[(p[u] * r[v] + r[u] * p[v]) / 2 - D[u][v]
              for v in I] for u in I]
        M = [[G[a][u] * G[b][v] + G[b][u] * G[a][v] - R[u][v]
              for v in I] for u in I]
        psd(F, "centered")
        psd(M, "uncentered")
        for u in I:
            need(D[u][u] == 0, "diagonal")
            need(r[u] * A <= p[u] + G[b][u] / s[b], "marginal")
            for v in I:
                need(0 <= D[u][v] <= p[u] * r[v] + r[u] * p[v],
                     "product bound")
        return A, D


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def torus(dims, odds):
    sites = list(product(*(range(d) for d in dims)))
    n = len(sites)
    I = range(n)
    add = [[sites.index(tuple((a+b) % d for a, b, d in zip(u, v, dims)))
            for v in sites] for u in sites]
    axes = [sites.index(tuple(int(i == j) for j in range(len(dims))))
            for i in range(len(dims))]
    # Each positive translation is included, even on a size-two circle.
    edges = [(u, add[u][e], a, b)
             for e, (a, b) in zip(axes, odds, strict=True) for u in I]
    model = Graph(n, edges)
    G, s = model.G[0], model.s[0]
    need(all(t == s for t in model.s), "inhomogeneous torus")
    A, P = {}, {}
    for x in I[1:]:
        A[x], D = model.law(0, x)
        P[x] = [sum(D[u][add[u][w]] for u in I) for w in I]
        need(P[x][0] == 0 and sum(P[x]) == 1, "displacement")
    for x in I[1:]:
        for y in I[1:]:
            need(A[x]*P[x][y] == A[y]*P[y][x], "reversal")
        need(sum(P[x][y]/A[y] for y in I[1:]) ==
             sum(P[y][x] for y in I[1:])/A[x] >= 1, "reverse sum")
        for m in range(1, n+1):
            # Worst possible mass over every subset of cardinality m.
            top = sum(sorted(P[x], reverse=True)[:m])
            need((s*top)**2 <= 4*m*dot(G, G), "set concentration")

    # Check derivative independently by tilting the full spin weight.
    for e in axes:
        raw = [0] * n
        for z, weight in model.configs:
            energy = sum(z[u]*z[add[u][e]] for u in I)
            for w in I:
                raw[w] += weight * z[0] * z[w] * energy
        dg = [Q(raw[w], model.total) - G[w]*n*G[e] for w in I]
        need(dg == [2*s*s*A[e]*z for z in P[e]], "bond response")

    # Coordinate reflection makes the transform equal to a product-cosine sum.
    cosine = {2: (1, -1), 3: (1, Q(-1, 2), Q(-1, 2)), 4: (1, 0, -1, 0)}
    for k in sites:
        chars = [prod(cosine[d][a*b % d] for d, a, b in zip(dims, k, w))
                 for w in sites]
        p = dot(G, chars)/s
        need(p > 0, "strict Fourier positivity")
        for e in axes:
            z = dot(P[e], chars)
            # cos(theta)^2=(1+cos(k_i))/2. Squaring only if left side positive.
            c2 = Q(1+chars[e], 2)
            lhs = z + p*p*(1-c2)/A[e]
            need(lhs <= 0 or lhs*lhs <= p*p*c2, "sine improvement")
            need(2*A[e]*(p-z) >= (1-chars[e])*p*p, "precision mode")
    print("torus", dims, odds, n-1, "nonzero roots,", n*len(axes), "mode tests")
    return [sum((i+1)*A[e]*P[e][w] for i, e in enumerate(axes)) /
            sum((i+1)*A[e] for i, e in enumerate(axes)) for w in I], [
                sum((i+1)*P[w][e] for i, e in enumerate(axes)) for w in I[1:]
            ], A


def check_currents():
    # Here a/b=exp(K). The three integer weights sum all copy counts
    # on an edge by absence, odd multiplicity or positive even multiplicity.
    edges = [(0, 1, 4, 3), (1, 2, 7, 5), (2, 0, 3, 2),
             (1, 3, 6, 5), (3, 4, 8, 7), (4, 2, 9, 8)]
    model = Graph(5, [(u, v, a*a, b*b) for u, v, a, b in edges])
    I = model.I
    rows = [[] for _ in I]
    for status in product(range(3), repeat=len(edges)):
        weight, boundary, mask = 1, 0, 0
        for j, (u, v, a, b) in enumerate(edges):
            event = status[j]
            weight *= (2*a*b, a*a-b*b, (a-b)**2)[event]
            if event:
                mask |= 1 << j
            if event == 1:
                boundary ^= (1 << u) | (1 << v)
        for root in I:
            sink = boundary ^ (1 << root)
            if sink.bit_count() == 1:
                rows[root].append((sink.bit_length()-1, mask, weight))
    comp = {}
    for a in I:
        for mask in range(1 << len(edges)):
            reach = {a}
            for _ in I:
                for j, (u, v, _, _) in enumerate(edges):
                    if (mask >> j) & 1 and (u in reach or v in reach):
                        reach.update((u, v))
            comp[a, mask] = reach
    for a, b in product(I, repeat=2):
        if a == b:
            continue
        A, D = model.law(a, b)
        table = [[0]*len(I) for _ in I]
        total = success = 0
        for u, left, first in rows[a]:
            for v, right, second in rows[b]:
                mass = first*second
                total += mass
                if b not in comp[a, left | right]:
                    success += mass
                    table[u][v] += mass
                    table[v][u] += mass
        need(Q(success, total) == A, "switched mass")
        need(all(Q(table[u][v], 2*success) == D[u][v] for u in I for v in I),
             "switched joint law")
    print("two currents: 20 ordered root pairs, full joint tables")


def check_local_tilt():
    # Free 2 x 2 x 2 cube. K_e=J_e log(2)/2. Heat only the lower square.
    # For m=exp(theta) drop the common positive factor log(2)/2 from H.
    for weights in [(1, 2, 1), (2, 1, 3), (1, 1, 1)]:
        edges = [(u, u ^ (1 << i), weights[i], u < 4 and i != 2)
                 for i in range(3) for u in range(8) if not ((u >> i) & 1)]
        tilted = []
        for m in (1, 2, 4, 8):
            z = x = y = xy = 0
            for sig in product((-1, 1), repeat=8):
                energy = sum(a*sig[u]*sig[v] for u, v, a, inside in edges if inside)
                spin = sum(sig[:4])**2
                mass = 2**sum(a*(m if inside else 1)
                              for u, v, a, inside in edges if sig[u] == sig[v])
                z += mass
                x += mass*energy
                y += mass*spin
                xy += mass*spin*energy
            # Restore the m-dependent normalization of the squared partition.
            exponent = m*sum(a for u, v, a, inside in edges if inside)
            tilted.append(Q(m*(z*xy-x*y), 2**exponent))
        need(min(tilted) > 0, "positive tilt")
        if weights == (1, 1, 1):
            # Independently reproduced with signed energies in check_box.py.
            need(tilted[1]/tilted[0] == Q(184183, 24750), "tilt normalization")
        for i in (1, 2):
            need(tilted[i]**2 <= tilted[i-1]*tilted[i+1], "log convexity")
    print("local tilt: 6 exact three-point inequalities")


def main():
    check_currents()
    check_local_tilt()
    graph = Graph(6, [(0, 1, 4, 3), (0, 2, 9, 7), (1, 2, 2, 1),
                      (0, 3, 7, 6), (3, 4, 9, 4), (4, 5, 6, 5)])
    need(len(set(graph.s)) > 1, "need nonconstant row sums")
    for i, j in product(graph.I, repeat=2):
        if i != j:
            graph.law(i, j)
    print("irregular graph: 30 ordered root pairs")
    for dims, odds in [((4, 3), [(5, 3), (9, 7)]),
                       ((2, 2, 3), [(5, 4), (7, 6), (9, 5)]),
                       ((2, 2, 2), [(8, 7), (7, 5), (3, 2)])]:
        rows = [torus(dims, z) for z in (odds, odds[::-1])]
        # Fixed-level algebra in (2) does not require equal susceptibilities.
        for first, second in [rows, rows[::-1]]:
            _, r1, _ = first
            L, r2, A = second
            factors = [r2[w-1]*A[w]/L[w] for w in A]
            need(len(set(factors)) == 1, "fixed normalization")
            lhs = sum(L[w]*r1[w-1]/r2[w-1] for w in A)
            need(lhs*factors[0] == sum(A[w]*r1[w-1] for w in A)
                 <= sum(r1), "mixed sampling")
    print("exact finite tests passed")


if __name__ == "__main__":
    main()
