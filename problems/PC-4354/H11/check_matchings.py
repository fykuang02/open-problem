"""Independent finite combinatorial checks for (J6) and (J7) in JOINT.md.

Run with Python 3.10 or later. Vertices are boxes and edges are seams.
The checks concern parity selection, deletion, and insertion probabilities.
The operator matrix elements and the proof for arbitrary sizes are separate.
"""

from collections import Counter
from fractions import Fraction
from math import comb


def check(condition, reason):
    if not condition:
        raise ArithmeticError(reason)


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit
        mask ^= bit


def grid(rows, cols):
    # Both vertices and edges use one-hot labels in separate bit masks.
    vertices = [1 << i for i in range(rows * cols)]
    adj = {v: {} for v in vertices}
    edges = {}
    black = 0
    for i, v in enumerate(vertices):
        r, c = divmod(i, cols)
        if (r + c) % 2:
            black |= v
        for j in ([i - 1] if c else []) + ([i - cols] if r else []):
            u = vertices[j]
            e = 1 << len(edges)
            edges[e] = u | v
            adj[u][v] = adj[v][u] = e
    return adj, edges, black


def neighborhoods(edges, endpoints):
    incident = sum(e for e, pair in edges.items() if pair & endpoints)
    closed = endpoints
    for e in bits(incident):
        closed |= edges[e]
    internal = sum(pair & closed == pair for pair in edges.values())
    conflict = sum(e for e, pair in edges.items() if pair & closed)
    check(incident.bit_count() <= 7 and closed.bit_count() <= 8, "neighborhood")
    check(internal <= 9 and conflict.bit_count() <= 23, "induced conflicts")
    return incident, conflict, (closed.bit_count(), internal, conflict.bit_count())


def enumerate_matchings(edges):
    # Include the new edge precisely when both ends are still uncovered.
    covers = {0: 0}
    for e, pair in edges.items():
        covers.update({m | e: mask | pair for m, mask in covers.items()
                       if not mask & pair})
    return covers


def cycles(adj, endpoints):
    # Fix one orientation of the marked edge. Walk back by a simple path.
    # The returned mask specifies the OLD matched edges on the cycle.
    start, end = bits(endpoints)

    def visit(v, seen, prescribed):
        length = seen.bit_count()
        for u, e in adj[v].items():
            if u == start and length >= 4:
                check(length % 2 == 0 and prescribed.bit_count() == length // 2 - 1,
                      "alternating cycle length")
                yield prescribed
            elif not seen & u:
                yield from visit(u, seen | u, prescribed | (e if length % 2 else 0))

    return list(visit(end, endpoints, 0))


def coefficient_bound(left, right, factor):
    # Check the proposed generating polynomial inequality coefficientwise.
    for j, count in left.items():
        check(count <= sum(v * right[j - i] for i, v in factor.items()),
              "coefficient bound")


def weight(poly, x):
    return sum(n * x**j for j, n in poly.items())


def family_check(adj, edges, black, family, induced):
    by_cover = {mask: m for m, mask in family.items()}
    check(len(by_cover) == len(family), "off-diagonal norm or H0 term")
    for m, mask in family.items():
        check(mask.bit_count() == 2 * m.bit_count()
              and (mask & black).bit_count() == m.bit_count(), "box parity")
        check(all(m ^ e in family for e in bits(m)), "deletion")

    Z = Counter(m.bit_count() for m in family)
    total = Counter()
    rates = []
    for e, pair in edges.items():
        incident, conflict, _ = neighborhoods(edges, pair)
        free = {m for m, mask in family.items() if not mask & pair}
        addable = {m for m in free if m | e in family}
        check(addable == {n ^ e for n in family if n & e}, "insertion bijection")

        # For fixed m and W_e the only possible partner has cover mask XOR pair.
        # The lookup tests both directions, independently of the insertion test.
        surviving = set()
        for m, mask in family.items():
            n = by_cover.get(mask ^ pair)
            if n is not None:
                check((m.bit_count() - n.bit_count()) % 2 == 1, "sublattice parity")
                surviving.add((m, n))
        check(surviving == {(m, m | e) for m in addable}
              | {(m | e, m) for m in addable}, "unaccounted cross term")
        Ze = Counter(m.bit_count() for m in addable)
        total.update(Ze)
        Z0 = Counter(m.bit_count() for m in free)

        if induced:
            check(all(m & ~conflict in addable for m in family), "conflict deletion")
            check(addable == {m for m in family if not m & conflict}, "conflict test")
            coefficient_bound(Z, Ze, {j: comb(23, j) for j in range(24)})
        else:
            removed = {m & incident for m in family}
            check(all(m & ~incident in free for m in family), "endpoint deletion")
            choices = Counter(m.bit_count() for m in removed)
            check(choices[0] == 1 and choices[1] <= 7 and choices[2] <= 9
                  and max(choices) <= 2, "endpoint multiplicities")
            coefficient_bound(Z, Z0, {0: 1, 1: 7, 2: 9})
            forbidden = set()
            counts = Counter()
            for required in cycles(adj, pair):
                d = required.bit_count()
                counts[d] += 1
                containing = {m for m in free if m & required == required}
                smaller = {m ^ required for m in containing}
                check(smaller <= free and len(smaller) == len(containing),
                      "cycle deletion injection")
                forbidden.update(containing)
            check(counts[1] <= 2 and counts[2] <= 6
                  and all(n <= 9**d for d, n in counts.items()), "cycle counts")
            check(forbidden == free - addable, "alternating cycle characterization")
            coefficient_bound(Z0 - Ze, Z0, counts)

        for x in (Fraction(7, 1000), Fraction(3, 400)):
            rate = weight(Ze, x) / weight(Z, x)
            if induced:
                lower = (1 + x)**-23
            else:
                lower = (1 - 2*x - 81*x*x/(1 - 9*x)) / (1 + 7*x + 9*x*x)
            check(0 < lower <= rate <= 1, "insertion rate")
            if x == Fraction(7, 1000):
                rates.append(rate)
    check(total == Counter({j - 1: j*n for j, n in Z.items() if j}), "sum Ze = Z'")
    return len(family), sum(total.values()), (10**6 * min(rates)) // 1


def run():
    # A central edge with its entire distance-two neighborhood present.
    _, large, _ = grid(5, 6)
    check(neighborhoods(large, (1 << 14) | (1 << 15))[2] == (8, 9, 23),
          "interior conflict neighborhood")
    for rows, cols, expected in [(3, 4, 823), (4, 4, 10012)]:
        adj, edges, black = grid(rows, cols)
        covers = enumerate_matchings(edges)
        check(len(covers) == expected, "total number of matchings")
        multiplicity = Counter(covers.values())
        unique = {m: s for m, s in covers.items() if multiplicity[s] == 1}
        induced = {m: s for m, s in covers.items()
                   if sum(pair & s == pair for pair in edges.values()) == m.bit_count()}
        check(induced.keys() <= unique.keys(), "induced subset")
        for name, family in (("induced", induced), ("unique", unique)):
            size, pairs, floor = family_check(adj, edges, black, family, name == "induced")
            print(f"PASS {rows}x{cols} {name}: {size} matchings, {pairs} insertions,"
                  f" min rate floor {floor} ppm at x=7/1000")


if __name__ == "__main__":
    run()
