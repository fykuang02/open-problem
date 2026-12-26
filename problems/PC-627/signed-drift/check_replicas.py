"""Exact checks of replicas.md (1)-(4) on a weighted triangular prism."""

from fractions import Fraction
from itertools import combinations, product
from math import prod


SITES = tuple(range(6))
SIGNS = tuple(product((-1, 1), repeat=6))
SUBSETS = tuple(s for n in range(7) for s in combinations(SITES, n))


def require(condition, description):
    if not condition:
        raise ArithmeticError(description)


def graph_weights(horizontal, vertical):
    # Two three-cycles and a perfect matching. The weights are exp(2 K_e).
    edges = [(i, 3 * (i // 3) + (i + 1) % 3, horizontal) for i in SITES]
    edges.extend((i, i + 3, vertical) for i in range(3))
    return edges


def restrict(rows, observed):
    result = {}
    for eps, row in rows.items():
        key = tuple(eps[i] for i in observed)
        old = result.get(key, (0, 0, 0))
        result[key] = tuple(x + y for x, y in zip(old, row))
    return result


def check(horizontal, vertical, b):
    a = 0
    edges = graph_weights(horizontal, vertical)
    weights = {
        c: prod(w for i, j, w in edges if c[i] == c[j]) for c in SIGNS
    }
    partition = sum(weights.values())

    def mean(test):
        return Fraction(sum(w * test(c) for c, w in weights.items()), partition)

    def pair(i, j):
        return mean(lambda c: c[i] * c[j])

    s = mean(lambda c: c[a] * sum(c))
    g = pair(a, b)
    rows = {}
    for eps in SIGNS:
        mass = plus = minus = 0
        doubled_mass = row_a = row_b = 0
        for c, wc in weights.items():
            d = tuple(x * y for x, y in zip(c, eps))
            weight = wc * weights[d]
            mass += weight
            plus += weight * c[a] * (sum(c) + sum(d))
            minus += weight * c[b] * (sum(c) - sum(d))
            doubled = prod(w * w for i, j, w in edges
                           if eps[i] == eps[j] and c[i] == c[j])
            doubled_mass += doubled
            row_a += doubled * c[a] * sum(c)
            row_b += doubled * c[b] * sum(c)
        require(plus * doubled_mass == (1 + eps[a]) * row_a * mass,
                "conditional plus susceptibility")
        require(minus * doubled_mass == (1 - eps[b]) * row_b * mass,
                "conditional minus susceptibility")
        rows[eps] = (Fraction(mass, partition**2),
                     Fraction(plus, partition**2) / s,
                     Fraction(minus, partition**2) / s)

    for x, y in combinations(SIGNS, 2):
        low = tuple(map(min, x, y))
        high = tuple(map(max, x, y))
        require(rows[low][0] * rows[high][0] >= rows[x][0] * rows[y][0],
                "overlap lattice condition")

    tables = {S: restrict(rows, S) for S in SUBSETS}
    require(tables[()][()] == (1, 1, 1), "normalizations")
    scores = {
        S: sum(F * H / P for P, F, H in table.values())
        for S, table in tables.items()
    }
    exact = (mean(lambda c: c[a] * c[b] * sum(c)**2)
             - g * mean(lambda c: sum(c)**2)) / (2 * s**2)
    require(scores[SITES] == exact, "replica covariance (1)")
    require(scores[(a, b)] == (1 - g) / (1 + g), "two-root bound")
    steps = third_marks = 0
    for S, table in tables.items():
        for x in SITES:
            if x in S:
                continue
            T = tuple(sorted(S + (x,)))
            require(scores[T] <= scores[S], "nested bound (2)")
            refined = restrict(rows, S + (x,))
            drop = 0
            for key, (P, F, H) in table.items():
                if F * H == 0:
                    continue
                P1, F1, H1 = refined[key + (1,)]
                r, p, w = 2 * P1 / P - 1, 2 * F1 / F - 1, 2 * H1 / H - 1
                require(p >= r >= w, "conditional FKG ordering")
                drop += F * H / P * (p - r) * (r - w) / (1 - r**2)
                if S == (a, b):
                    l, k = pair(a, x), pair(b, x)
                    q = mean(lambda c: c[a] * c[b] * c[x] * sum(c)) / s
                    target = ((l**2 - k**2) / (1 - g**2),
                              (l - k * q) / (1 - g), (l * q - k) / (1 - g))
                    require((r, p, w) == target, "third mark (4)")
                    third_marks += 1
            require(drop == scores[S] - scores[T], "decrement (3)")
            steps += 1
    require((steps, third_marks) == (192, 4), "coverage")
    print(f"weights=({horizontal},{vertical}) roots=({a},{b}) "
          f"two_marks={scores[(a,b)]} full={exact} "
          f"decrements={steps} third_marks={third_marks}")


if __name__ == "__main__":
    for h, v in ((2, 3), (5, 2)):
        for other in (1, 3):
            check(h, v, other)
