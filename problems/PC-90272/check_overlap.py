"""Exact finite tests of overlap.md. No external data or optional modules."""
from fractions import Fraction as Q
from itertools import product, combinations
from math import prod, factorial
from collections import Counter, defaultdict


def require(test, *args):
    if not test:
        raise ArithmeticError(args)


def replica_test(fields, edges, endpoints, sites):
    # Integer spin weights proportional to products of 1+t sigma or
    # 1+t sigma_i sigma_j. Fields and bonds specified as tanh values.
    spins = list(product((-1, 1), repeat=len(fields)))
    a, b = endpoints
    weights = {}
    for x in spins:
        value = prod(d + n*x[i] for i, (n, d) in enumerate(fields))
        value *= prod(d + n*x[i]*x[j] for i, j, n, d in edges)
        if value:
            weights[x] = value
    total = sum(weights.values())
    means = [sum(w*x[i] for x, w in weights.items()) for i in range(len(fields))]
    centered = {x: [total*v-m for v, m in zip(x, means)] for x in weights}
    # H is scaled by total^2 here. Signed samples need not be positive.
    masses = Counter()
    table = {}
    negative = False
    for x, y in product(weights, repeat=2):
        h = sum(centered[x][i]*centered[y][i] for i in sites)
        u = tuple(xx+yy for xx, yy in zip(x, y))
        if u in table:
            require(table[u] == h, u)
        table[u] = h
        mass = weights[x]*weights[y]*(x[a]-y[a])*(x[b]-y[b])//2
        negative |= mass < 0
        masses[u] += mass
    require(min(masses.values()) >= 0, "conditional positivity")

    def moment(seq):
        return sum(w*prod(centered[x][i] for i in seq)
                   for x, w in weights.items())

    for k in range(6):
        lhs = total**2*sum(w*table[u]**k for u, w in masses.items())
        rhs = sum(moment((a, b)+z)*moment(z) - moment((a,)+z)*moment((b,)+z)
                  for z in product(sites, repeat=k))
        require(lhs == rhs, "O2", k)
        if k == 1:
            require(-lhs == sum(moment((a, i))*moment((b, i)) for i in sites))
    covariance = Q(sum(masses.values()), total**2)
    return covariance, negative


def geometry(side):
    # side is even. Run a snake on the cubic mesh and then subdivide.
    plane = [(x, y) for y in range(side)
             for x in (range(side) if y % 2 == 0 else reversed(range(side)))]
    vertices = [(x, y, z) for z in range(side)
                for x, y in (plane if z % 2 == 0 else plane[::-1])]
    require(len(set(vertices)) == side**3)
    require(vertices[0] == (0, 0, 0) and vertices[-1] == (0, 0, side-1))
    path = []
    for v, w in zip(vertices, vertices[1:]):
        require(sum(abs(i-j) for i, j in zip(v, w)) == 1)
        for t in range(4):
            path.append(tuple((4-t)*i+t*j for i, j in zip(v, w)))
    path.append(tuple(4*i for i in vertices[-1]))
    occupied = set(path)
    require(len(occupied) == len(path) == 4*(side**3-1)+1)
    for i, v in enumerate(path):
        adjacent = {tuple(u+(j == axis)*sign for j, u in enumerate(v))
                    for axis in range(3) for sign in (-1, 1)} & occupied
        require(adjacent == set(path[max(0, i-1):i] + path[i+1:i+2]))
    return len(path)


def components(arrows):
    # A self choice encodes no arrow.
    groups = [{i} for i in range(len(arrows))]
    for i, j in enumerate(arrows):
        u = next(g for g in groups if i in g)
        v = next(g for g in groups if j in g)
        if u != v:
            groups.remove(v)
            u.update(v)
    return groups


def graph_test(n):
    counts = Counter()
    for arrows in product(range(n), repeat=n):
        groups = components(arrows)
        counts[len(groups)] += 1
        for g in groups:
            root = min(g)
            edges = [(i, arrows[i]) for i in g if i != arrows[i]]
            while len(g) > 1:
                degree = Counter(v for edge in edges for v in edge)
                require(all(1 <= degree[v] for v in g))
                leaves = [v for v in g-{root} if degree[v] == 1]
                options = leaves or [v for v in g-{root} if degree[v] == 2]
                for v in options:
                    sub = [(i, j) for i, j in edges if v != i and v != j]
                    h = {root}
                    for _ in range(len(g)):
                        for i, j in sub:
                            if i in h or j in h:
                                h.update([i, j])
                    if h == g-{v}:
                        g.remove(v)
                        edges = sub
                        break
                else:
                    raise ArithmeticError("peeling", arrows)

    for m, count in counts.items():
        bound = 0
        for cuts in combinations(range(1, n), m-1):
            sizes = [b-a for a, b in zip((0,)+cuts, cuts+(n,))]
            bound += factorial(n)*prod(s**s for s in sizes)//prod(factorial(s) for s in sizes)
        require(count*factorial(m) <= bound)
    return sum(counts.values())


if __name__ == "__main__":
    fields = [(1, 4), (-2, 3), (1, 2), (-1, 7)]
    edges = [(0, 1, 1, 3), (1, 2, 1, 5), (2, 3, 2, 7), (3, 0, 1, 4)]
    for f, e, connected in [(fields, edges, True),
                            (fields, edges[:2], False),
                            (fields[:2]+[(1, 1)]+fields[3:], edges, True),
                            ([(0, 1)]*4, edges, True)]:
        cov, has_negative = replica_test(f, e, (0, 3), range(4))
        require((cov > 0) == connected and has_negative)
        print("conditional positivity and O2 at orders 0..5, covariance", cov)
    print("graphs", [graph_test(n) for n in range(2, 7)])
    print("induced path sizes", [geometry(side) for side in (2, 4, 6, 10, 16)])
    print("PASS")
