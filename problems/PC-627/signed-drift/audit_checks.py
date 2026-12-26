"""Exact checks of replica branches, bridge corrections and cycle responses.

Run python -I -B -OO audit_checks.py with Python 3.10 or later.
The two adjacent verifiers supply the graphs and finite enumeration helpers.
"""

from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations, product
from math import prod
from pathlib import Path


def adjacent(name):
    path = Path(__file__).resolve().with_name(name + ".py")
    spec = spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(path)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def require(condition, description):
    if not condition:
        raise ArithmeticError(description)


def overlap_rows(graph, horizontal, vertical, b):
    """Sum over ordered spin pairs, retaining their coordinatewise overlap."""
    edges = graph.graph_weights(horizontal, vertical)
    spins = [(c, sum(c), prod(w for i, j, w in edges if c[i] == c[j]))
             for c in graph.SIGNS]
    # Common factors 1/Z^2 in masses and 1/(s Z^2) in the two first
    # moments cancel in the comparison of a node with its children.
    rows = {eps: [0, 0, 0] for eps in graph.SIGNS}
    for (c, tc, wc), (d, td, wd) in product(spins, repeat=2):
        eps = tuple(x * y for x, y in zip(c, d))
        row = rows[eps]
        row[0] += wc * wd
        row[1] += wc * wd * c[0] * (tc + td)
        row[2] += wc * wd * c[b] * (tc - td)
    return rows


def check_branches():
    graph = adjacent("check_replicas")
    zero = ties = strict = 0
    for (horizontal, vertical), b in product(((2, 3), (5, 2)), (1, 3)):
        rows = overlap_rows(graph, horizontal, vertical, b)
        for S in graph.SUBSETS:
            nodes = graph.restrict(rows, S)
            for x in graph.SITES:
                if x in S:
                    continue
                refined = graph.restrict(rows, S + (x,))
                for signs, (mass, F, H) in nodes.items():
                    where = (horizontal, vertical, b, S, signs, x)
                    children = [refined[signs + (v,)] for v in (-1, 1)]
                    require(all(m > 0 and f >= 0 and h >= 0
                                for m, f, h in children), ("node weights", where))
                    require(tuple(map(sum, zip(*children))) == (mass, F, H),
                            ("node partition", where))
                    # Compare the mass-weighted products at this node alone.
                    before = Fraction(F * H, mass)
                    after = sum(Fraction(f * h, m) for m, f, h in children)
                    if before == 0:
                        require(after == 0, ("zero branch", where))
                        zero += 1
                        continue
                    m1, f1, h1 = children[1]
                    r = Fraction(2 * m1, mass) - 1
                    p = Fraction(2 * f1, F) - 1
                    w = Fraction(2 * h1, H) - 1
                    require(p >= r >= w, ("conditional ordering", where))
                    drop = before * (p - r) * (r - w) / (1 - r**2)
                    require(before - after == drop, ("replicas (3)", where))
                    if drop == 0:
                        ties += 1
                    else:
                        strict += 1
    require((zero, ties, strict) == (2808, 60, 2964), "branch coverage")
    print(f"Replica branches: {zero + ties + strict} checked, {zero} zero products, "
          f"{ties} positive ties, {strict} strict decreases")


def check_type_derivatives():
    graph = adjacent("check_bridges")
    configs = tuple(graph.colorings())
    types = graph.TYPES
    # As in check_bridges, differentiate first, then substitute rational
    # values for exp(K_i) and formal factors t_i standing for K_i. These
    # extra points exercise 1 - mu_odd < 0, the physical sign in (6).
    points = ((Fraction(2, 3), Fraction(1), Fraction(4, 3)),
              (Fraction(7, 10), Fraction(5, 4), Fraction(17, 12)))
    pairs = negatives = 0
    for values, sinks in graph.TESTS:
        z = tuple(map(Fraction, values))
        _, vacuum, vac_cov = graph.spin_moments(z, graph.VERTICES)
        _, source, src_cov = graph.spin_moments(z, graph.VERTICES, sinks)
        exterior = {c: graph.spin_moments(z, graph.VERTICES - c)
                    for c in {key[1] for _, key, _ in configs}}
        for t in points:
            total, groups = graph.current_moments(z, t, sinks, configs)
            defect = [Fraction(0) for _ in types]
            for key, group in groups.items():
                cut, _, H, T = graph.check_group(
                    key, group, z, t, sinks, vacuum, exterior[key[1]])
                if cut:
                    require(any(H) and all(group.covariance(i, i) < 0
                                           for i in types if H[i] > 0),
                            ("localization (6)", values, t, key))
                    negatives += 1
                for i in types:
                    defect[i] += group.mass * H[i] * T
            tau = [defect[i] / total.B[i] for i in types]

            # E B_i = K_i Delta_i with Delta_i the difference of spin
            # energy means. In log(P_i/p_i), drop the common normalization.
            # The thermal log derivative of K_i/p_i gives mu_odd, and
            # differentiating log Delta_i gives the covariance difference.
            derivative = []
            for i in types:
                mu = 2 * t[i] * (z[i]**4 + 1) / (z[i]**4 - 1)
                delta = source[i] - vacuum[i]
                require(delta > 0, ("missing marked type", values, i))
                slope = sum(t[j] * (src_cov[i, j] - vac_cov[i, j]) for j in types)
                derivative.append(mu + slope / delta)
            for i, j in combinations(types, 2):
                require(tau[i] - tau[j] == derivative[i] - derivative[j],
                        ("localization (9)", values, t, i, j))
                pairs += 1
    require((pairs, negatives) == (18, 112), "marked type coverage")
    print(f"Marked types: {pairs} log-odds derivatives, "
          f"{negatives} groups with negative corrections")


def check_cycles():
    """Differentiate the two transfer eigenvalues before specialization."""
    graph = adjacent("check_kernel")
    entries = 0
    for n, u, v in ((3, 5, 3), (4, 16, 15), (5, 3, 2), (6, 2, 1), (7, 3, 1)):
        t = Fraction(u*u-v*v, u*u+v*v)  # tanh(K) given exp(K) = u/v
        den = 1 + t**n
        row = [(t**j + t**(n-j))/den for j in range(n)]
        slope = [Fraction(0)]
        for j in range(1, n):
            dnum = j*t**(j-1) + (n-j)*t**(n-j-1)
            slope.append((1-t*t)*(dnum - row[j]*n*t**(n-1))/den)
        spin, kernel = graph.spin_kernel(n, u, v)
        require(spin == row and slope == [line[1] for line in kernel],
                ("transfer matrix", n))
        tables = graph.current_tables(n, u, v)
        joint = [graph.disconnected_row(n, j, tables[0], tables[j])
                 for j in range(n)]
        a = [p for p, _ in joint]
        require(sum(slope) == 2*sum(row)**2*a[1], ("susceptibility", n))
        forward = [p/a[1] for p in joint[1][1]]
        require(forward == [s/sum(slope) for s in slope], ("row derivative", n))
        backward = sum(joint[j][1][1]/a[j] for j in range(1, n))
        require(backward/a[1] == sum(forward[j]/a[j] for j in range(1, n)),
                ("total reverse probability", n))
        entries += n
    require(entries == 25, "cycle coverage")
    print(f"Five cycles C3 to C7: {entries} row derivatives and 5 reverse sums")


if __name__ == "__main__":
    check_branches()
    check_type_derivatives()
    check_cycles()
