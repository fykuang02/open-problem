"""Exact direct current-support audit of PC-627. Run python -I -B -OO second.py.

Each edge is (a,b,p,q) with exp(K_e)=p/q. Multiplying a single current by
prod_e 2pq makes all three multiplicity classes integral. No truncation.
No induced-component recursion or FK statistics are used.
"""
from collections import defaultdict
from fractions import Fraction
from functools import cache
from itertools import product
from math import prod


def check(condition, *context):
    if not condition:
        raise ArithmeticError(context)


def pair(a, b):
    return (1 << a) ^ (1 << b)


def run(name, n, edges, prism=False):
    vertices = range(n)
    m = len(edges)
    bits = [1 << e for e in range(m)]
    ends = [pair(a, b) for a, b, _, _ in edges]
    full = (1 << n) - 1

    @cache
    def spin(domain):
        # Average over free spins. Isolated sites outside the domain cancel.
        bonds = [(end, p, q) for end, (_, _, p, q) in zip(ends, edges)
                 if (end & domain) == end]
        weights = [prod(2*(q if (end & s).bit_count() == 1 else p)**2
                        for end, p, q in bonds) for s in range(1 << n)]
        result = []
        for source in range(1 << n):
            num = sum((-w if (s & source).bit_count() % 2 else w)
                      for s, w in enumerate(weights))
            check(num % (1 << n) == 0, "spin normalization", domain, source)
            result.append(num >> n)
        return result

    z = spin(full)
    # A single current is specified up to parity and support. For a marked
    # edge also store its exactly-one-copy submass divided by K_e.
    coeff = [(2*p*q, p*p-q*q, (p-q)**2) for _, _, p, q in edges]
    law = defaultdict(lambda: defaultdict(int))
    mark = defaultdict(lambda: defaultdict(int))
    for state in product(range(3), repeat=m):
        support = source = 0
        weight = 1
        for e, k in enumerate(state):
            weight *= coeff[e][k]
            if k:
                support |= bits[e]
            if k == 1:
                source ^= ends[e]
        law[source][support] += weight
        for e, k in enumerate(state):
            if k == 1:
                mark[source, e][support ^ bits[e]] += weight // coeff[e][1] * coeff[e][0]
    for source in range(1 << n):
        check(sum(law[source].values()) == z[source], "one current", source)

    # Reachability by repeated growth from each vertex in each support.
    reach = []
    for support in range(1 << m):
        connected = []
        for v in vertices:
            c = 1 << v
            prev = 0
            while prev != c:
                prev = c
                for flag, end in zip(bits, ends):
                    if (flag & support) and (end & c):
                        c |= end
            connected.append(c)
        reach.append(connected)

    @cache
    def union(s, t):
        if s > t:
            return union(t, s)
        masses = [0] * (1 << m)
        for u, w in law[s].items():
            for v, h in law[t].items():
                masses[u | v] += w*h
        check(sum(masses) == z[s]*z[t], "pair normalization", s, t)
        return masses

    @cache
    def separate(a, b, s, t):
        return sum(w for u, w in enumerate(union(s, t)) if not (reach[u][a] >> b & 1))

    @cache
    def bridges(y, x, e):
        # Remove a unique copy on edge e of either color. Count if the
        # sources y,x become disconnected in the remaining summed support.
        s = pair(y, x)
        answer = 0
        for first, second in [(s, 0), (0, s)]:
            amount = sum(w*h for u, w in mark[first, e].items()
                         for v, h in law[second].items()
                         if not (v & bits[e]) and not (reach[u | v][y] >> x & 1))
            if first == 0:
                check(amount == 0, "empty-color separating copy", y, x, e)
            answer += amount
        return answer

    def response(y, x, e):
        s = pair(y, x)
        return z[s ^ ends[e]]*z[0] - z[s]*z[ends[e]]

    cases = degenerate = 0
    for e, (a, b, _, _) in enumerate(edges):
        for y, x in product(vertices, repeat=2):
            s = pair(y, x)
            raw = separate(a, b, s ^ ends[e], 0)
            swap1 = separate(a, b, pair(a, y), pair(b, x))
            swap2 = separate(a, b, pair(a, x), pair(b, y))
            count = bridges(min(y, x), max(y, x), e)
            check(0 <= response(y, x, e) == raw == swap1 + swap2 == count,
                  "local response", y, x, e, raw, swap1, swap2, count)
            cases += 1
            degenerate += len({a, b, y, x}) < 4
    print(name, "PASS responses and bridges", cases, "with repeated labels", degenerate)

    # The tail bound used at infinite volume starts with a finite switch.
    # Count actual reachability before applying the upper bound.
    tails = 0
    for a, b, _, _ in edges:
        for y, x, t in product(vertices, repeat=3):
            s, r = pair(a, y), pair(b, x)
            mass = z[s]*z[r] - separate(a, t, s, r)
            check(0 <= mass <= z[pair(y, t)]*z[r ^ pair(a, t)] <= z[pair(y, t)]*z[0],
                  "connection majorant", a, b, y, x, t)
            tails += 1
    # Two separate root clusters can be disjoint but linked in the sum.
    missed = sum(w*h for u, w in law[0].items() for v, h in law[0].items()
                 if not (reach[u][0] & reach[v][1]) and (reach[u | v][0] & 2))
    check(missed > 0, "root-overlap control")
    print(name, "PASS connection bounds", tails, "and root-overlap control")

    def row(y):
        return sum(z[pair(y, x)] for x in vertices)

    for y in vertices:
        size = 0
        for x in vertices:
            s = pair(y, x)
            for t in vertices:
                mass = z[s]*z[0] - separate(y, t, s, 0)
                check(mass == z[pair(x, t)]*z[pair(y, t)], "root switch", y, x, t)
            size += sum(w*reach[u][y].bit_count() for u, w in enumerate(union(s, 0)))
        check(size == sum(z[pair(y, t)]*row(t) for t in vertices), "size", y)
        if y == 0:
            print(name, "E|C0| - chi(0) =", Fraction(size - row(0)**2, row(0)*z[0]))
            check((size == row(0)**2) == prism, "transitivity control")

    tests = 0
    for domain in range(1, full):
        g = spin(domain)
        outgoing = []
        for a, b, p, q in edges:
            if not (domain >> a & 1):
                a, b = b, a
            if (domain >> a & 1) and not (domain >> b & 1):
                outgoing.append((a, b, Fraction(p*p-q*q, p*p+q*q)))
        for y, x in product(vertices, repeat=2):
            if domain >> y & 1:
                bound = g[pair(y, x)]*z[0] + sum(k*g[pair(y, a)]*z[pair(b, x)]
                                                for a, b, k in outgoing)
                check(z[pair(y, x)]*g[0] <= bound, "first exit", domain, y, x)
                tests += 1
    print(name, "PASS first-exit bounds", tests)

    if prism:
        # C3 x P2. A triangle vertex has two neighbors on the ring and one
        # across the layers. At zero displacement the plane passes through 0.
        coords = [(v % 3, v // 3) for v in vertices]
        for j, (b, degree, axis) in enumerate([(1, 2, range(6)), (3, 1, range(6, 9))]):
            d = {(y, x): separate(0, b, pair(0, y), pair(b, x))
                 for y, x in product(vertices, repeat=2)}
            chi_prime = sum(response(0, x, e) for x in vertices for e in axis)
            check(chi_prime == degree*sum(d.values()) > 0, "chi", j)
            for i in (0, 1):
                plane_prime = sum(response(0, x, e) for x in vertices if coords[x][i] == 0
                                  for e in axis)
                equal = sum(h for (y, x), h in d.items() if coords[y][i] == coords[x][i])
                check(0 < plane_prime == degree*equal < chi_prime, "plane", i, j)
                if i == j:
                    wrong = sum(h for (y, x), h in d.items()
                                if (coords[x][i]-coords[y][i]-coords[b][i]) % (3-i) == 0)
                    check(wrong != equal, "absolute-coordinate control", j)
            print(name, "PASS both plane responses, degree", degree)


if __name__ == "__main__":
    run("nonuniform", 5, [(0, 1, 5, 4), (1, 2, 7, 6), (2, 3, 4, 3),
                          (3, 0, 9, 7), (1, 4, 8, 5), (1, 4, 13, 12), (2, 4, 6, 5)])
    ring = [(3*h + j, 3*h + (j+1) % 3, 5, 4) for h in range(2) for j in range(3)]
    run("prism", 6, ring + [(j, j+3, 7, 6) for j in range(3)], prism=True)
