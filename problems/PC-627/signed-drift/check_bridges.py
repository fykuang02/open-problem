"""Exact small-graph checks of the marked-bridge and conditional identities.

Run python -I -B -OO check_bridges.py with Python 3.10 or later.

We fix rational z_i = exp(K_i). Factors K_i outside exponentials are
formal indeterminates t_i. Each type occurs on at most two edges. In the
seven-state expansion each edge weight and its copy-count numerator are
affine in t_i. Thus all unnormalized moments checked below have degree at
most two separately in each t_i. We check that every group mass is constant
on a three-point tensor grid. The first moments then interpolate to their
linear predictions. Thus their products in the covariance formulas have
degree at most two per indeterminate, as do the predicted covariances.
Interpolation therefore checks the identities for t_i = log(z_i) without
numerical logarithms or truncation.
"""

from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import prod


# Triangle with one pendant edge, rooted at 0. The first type is repeated.
EDGES = ((0, 1, 0), (1, 2, 1), (0, 2, 0), (2, 3, 2))
VERTICES = frozenset(range(4))
TYPES = range(3)
PAIRS = tuple(product(TYPES, repeat=2))
TESTS = (((2, 3, 5), (1, 1, 1, 16)),
         ((3, 4, 2), (1, 0, 1, 8)),
         ((2, 2, 3), (0, 2, 1, 5)))
GRID = (F(1, 7), F(1, 5), F(1, 3))


def equal(actual, expected, label):
    if actual != expected:
        raise ArithmeticError(f"{label}: {actual} != {expected}")


def spin_moments(z, vertices, sinks=None):
    """Spin expansion with optional insertion sum_x a_x sigma_0 sigma_x."""
    rows = []
    for signs in product((-1, 1), repeat=len(vertices)):
        spins = dict(zip(sorted(vertices), signs))
        weight = F(1)
        energy = [0] * 3
        for a, b, i in EDGES:
            if a in vertices and b in vertices:
                s = spins[a] * spins[b]
                weight *= z[i] ** s
                energy[i] += s
        if sinks is not None:
            weight *= spins[0] * sum(sinks[x] * spins[x] for x in vertices)
        rows.append((weight, energy))
    total = sum(w for w, _ in rows)
    mean = [sum(w * v[i] for w, v in rows) / total for i in TYPES]
    cov = {(i, j): sum(w * v[i] * v[j] for w, v in rows) / total
           - mean[i] * mean[j] for i, j in PAIRS}
    return total / (2 ** len(vertices)), mean, cov


# Parities in the two currents, then copy class 0, 1, or 2 meaning >= 2.
STATES = ((0, 0, 0), (0, 0, 2), (1, 1, 2),
          (1, 0, 1), (1, 0, 2), (0, 1, 1), (0, 1, 2))


def edge_table(z, t):
    """Each row gives total weight and weight times the mean copy count."""
    c, s = (z + 1 / z) / 2, (z - 1 / z) / 2
    single = (t, t)
    odd_many = (c * s - t, t * (c * c + s * s - 1))
    return ((F(1), F(0)), (c * c - 1, 2 * t * c * s),
            (s * s, 2 * t * c * s), single, odd_many, single, odd_many)


def reach(states, skip=None):
    seen = {0}
    for _ in VERTICES:
        for e, (a, b, _) in enumerate(EDGES):
            if e != skip and STATES[states[e]][2] and (a in seen or b in seen):
                seen.update((a, b))
    return frozenset(seen)


def colorings():
    """Enumerate source pairs. Record bridges by deleting singleton copies."""
    for states in product(range(len(STATES)), repeat=len(EDGES)):
        src, vac = 1, 0  # toggle the root first, leaving just the sink
        for (a, b, _), state in zip(EDGES, states):
            p, q, _ = STATES[state]
            mask = (1 << a) ^ (1 << b)
            src ^= p * mask
            vac ^= q * mask
        if vac or src.bit_count() != 1:
            continue
        x = src.bit_length() - 1
        component = reach(states)
        bridges = [0] * 3
        marked = []
        for e, (a, b, i) in enumerate(EDGES):
            p, q, size = STATES[states[e]]
            if size == 1 and x not in reach(states, e):
                bridges[i] += 1
            # Keep only the rooted component. Erase all exterior states.
            if a in component and b in component and size:
                marked.append((e, p ^ q))  # 1 for odd, 0 for positive even
        yield states, (x, component, tuple(marked)), bridges


class Moments:
    def __init__(self):
        self.mass = F(0)
        self.B = [F(0)] * 3
        self.N = [F(0)] * 3
        self.BN = {ij: F(0) for ij in PAIRS}

    def add(self, w, bridges, counts):
        self.mass += w
        for i in TYPES:
            self.B[i] += w * bridges[i]
            self.N[i] += w * counts[i]
        for i, j in PAIRS:
            self.BN[i, j] += w * bridges[i] * counts[j]

    def covariance(self, i, j):
        return self.BN[i, j] / self.mass - self.B[i] * self.N[j] / self.mass**2


def current_moments(z, t, sinks, configs):
    tables = [edge_table(z[i], t[i]) for _, _, i in EDGES]
    total = Moments()
    groups = defaultdict(Moments)
    for states, key, bridges in configs:
        if not sinks[key[0]]:
            continue
        rows = [table[state] for table, state in zip(tables, states)]
        weight = sinks[key[0]] * prod(w for w, _ in rows)
        counts = [F(0)] * 3
        for (_, _, i), (w, num) in zip(EDGES, rows):
            counts[i] += num / w
        total.add(weight, bridges, counts)
        groups[key].add(weight, bridges, counts)
    return total, groups


def separating_edges(x, marked):
    """Independent support check by singleton cuts separating 0 and x."""
    answer = set()
    for subset in range(1 << len(VERTICES)):
        if not subset & 1 or subset & (1 << x):
            continue
        crossing = [e for e, _ in marked
                    if ((subset >> EDGES[e][0]) ^ (subset >> EDGES[e][1])) & 1]
        if len(crossing) == 1:
            answer.add(crossing[0])
    return answer


def check_group(key, group, z, t, sinks, vacuum, exterior):
    x, component, marked = key
    outer_partition, outside, _ = exterior
    predicted = F(sinks[x], 2 ** (len(component)-1)) * outer_partition**2
    cut = separating_edges(x, marked)
    centered = [2 * t[i] * (outside[i] - vacuum[i]) for i in TYPES]
    bridges = [F(0)] * 3
    correction = [F(0)] * 3
    for e, odd in marked:
        i = EDGES[e][2]
        a = z[i] ** 2
        predicted *= (a - 1/a)/2 if odd else (a + 1/a)/2 - 1
        y = z[i] ** (4 if odd else 2)
        mu = 2 * t[i] * (y + 1) / (y - 1)
        centered[i] += mu
        if e in cut:
            equal(odd, 1, "parity on separating edge")
            p = 4 * t[i] / (z[i] ** 2 - z[i] ** -2)
            bridges[i] += p
            correction[i] += p * (1 - mu)
    equal(group.mass, predicted, "retained component weight")
    for i in TYPES:
        equal(group.B[i] / group.mass, bridges[i], "conditional bridges")
        equal(group.N[i] / group.mass - 2 * t[i] * vacuum[i], centered[i],
              "conditional centered copies")
    for i, j in PAIRS:
        equal(group.covariance(i, j), correction[i] if i == j else 0,
              "conditional covariance correction")
    return bool(cut), any(correction), bridges, sum(centered)


def main():
    configs = tuple(colorings())
    evaluations = groups_checked = cuts = corrections = 0
    for values, sinks in TESTS:
        z = tuple(map(F, values))
        partition, vacuum, vac_cov = spin_moments(z, VERTICES)
        inserted, source, src_cov = spin_moments(z, VERTICES, sinks)
        outside = {c: spin_moments(z, VERTICES - c)
                   for c in {key[1] for _, key, _ in configs}}
        reference_masses = None
        for t in product(GRID, repeat=3):
            total, groups = current_moments(z, t, sinks, configs)
            equal(total.mass, partition * inserted, "two-current normalization")
            masses = {key: g.mass for key, g in groups.items()}
            if reference_masses is None:
                reference_masses = masses
            equal(masses, reference_masses, "marked component masses")
            for i in TYPES:
                first = t[i] * (source[i] - vacuum[i])
                equal(total.B[i] / total.mass, first, "bridge derivative")
                equal(total.N[i] / total.mass - 2 * t[i] * vacuum[i],
                      first, "centered copies")
            for i, j in PAIRS:
                second = t[i] * t[j] * (src_cov[i, j] - vac_cov[i, j])
                if i == j:
                    second += t[i] * (source[i] - vacuum[i])
                equal(total.covariance(i, j), second, "mixed log derivative")
            evaluations += 1
            marked_defect = [F(0)] * 3
            for key, group in groups.items():
                has_cut, corrected, H, T = check_group(
                    key, group, z, t, sinks, vacuum, outside[key[1]])
                for i in TYPES:
                    marked_defect[i] += group.mass * H[i] * T
                cuts += has_cut
                corrections += corrected
                groups_checked += 1
            # Compare the pairwise expression, including the bounded local
            # correction, to the exact marked raw cross moments. These tests
            # at the grid values supplement the interpolation argument above.
            tau = [marked_defect[i] / total.B[i] for i in TYPES]
            shift = [1 - 2*t[i]*(z[i]**4+1)/(z[i]**4-1) for i in TYPES]
            centered = [sum(total.BN[i,j] for j in TYPES) / total.B[i]
                        - 2 * sum(t[j]*vacuum[j] for j in TYPES) for i in TYPES]
            equal(centered, [tau[i]+shift[i] for i in TYPES], "marked type defect")
            h = (2, -1, 3)
            P = [b / sum(total.B) for b in total.B]
            hmean = sum(P[i]*h[i] for i in TYPES)
            raw = sum(P[i]*(h[i]-hmean)*(centered[i]-shift[i]) for i in TYPES)
            pairwise = sum(P[i]*P[j]*(h[i]-h[j])*(tau[i]-tau[j])
                           for i, j in PAIRS if i < j)
            equal(raw, pairwise, "pairwise comparison")
    if not 0 < corrections <= cuts < groups_checked:
        raise ArithmeticError("missing nontrivial conditional cases")
    print(f"{len(TESTS)} spin inputs, {evaluations} interpolation evaluations")
    print(f"{3*evaluations} bridge means, {3*evaluations} centered copy means, "
          f"{9*evaluations} mixed derivatives")
    print(f"{groups_checked} conditional evaluations, {cuts} with separating edges, "
          f"{corrections} with nonzero covariance correction")
    print(f"{3*groups_checked} conditional bridge means, "
          f"{3*groups_checked} conditional centered copy means, "
          f"{9*groups_checked} conditional covariance entries")
    print(f"{groups_checked} component masses, {3*evaluations} marked type defects, "
          f"{evaluations} pairwise comparisons")


if __name__ == "__main__":
    main()
