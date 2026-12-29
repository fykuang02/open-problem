"""Exact finite checks of the one-plane switch in slabs.md.

Run with python -I -B -OO check_slabs.py. No model data or dependencies
are imported. These checks do not estimate infinite-volume exponents.
"""

from collections import defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations, product


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def sites(mask):
    while mask:
        low = mask & -mask
        yield low.bit_length() - 1
        mask ^= low


def pair(a, b):
    return (1 << a) ^ (1 << b)


def enumerate_currents(edges, reflection, below, plane):
    """Return scaled integer weights by source set and folded vacant region.

    At K=log(d), multiply all current weights of one edge by 2d.
    The sums for zero, positive even, and odd multiplicities then equal
    2d, (d-1)^2, and d^2-1. Do not truncate multiplicities. Only the
    odd class changes the source set, while both occupied classes connect.
    """
    masks = {0} | {pair(a, b) for a, b in combinations(sites(below), 2)}
    folded = {}
    weights = {(0, 0): 1}
    # Eliminate upper vertices first. Discard a partial boundary only
    # when no assignment on remaining edges can produce a required mask.
    ordered = sorted(edges, reverse=True)
    for j, (a, b, d) in enumerate(ordered):
        remaining = 0
        for u, v, _ in ordered[j + 1:]:
            remaining |= pair(u, v)
        allowed = {src & ~remaining for src in masks}
        edge = pair(min(a, reflection[a]), min(b, reflection[b]))
        # Plane edges affect parity and weights, but reaching a plane
        # vertex already counts as reaching the plane.
        bit = 0 if not edge & below else 1 << folded.setdefault(edge, len(folded))
        nxt = defaultdict(int)
        for (src, support), weight in weights.items():
            if src & ~remaining in allowed:
                nxt[src, support] += weight * (2 * d)
                nxt[src, support | bit] += weight * (d - 1) ** 2
            other = src ^ pair(a, b)
            if other & ~remaining in allowed:
                nxt[other, support | bit] += weight * (d * d - 1)
        weights = nxt

    @cache
    def unconnected(support):
        occupied = [edge for edge, j in folded.items() if support & (1 << j)]
        reached = plane
        while True:
            old = reached
            for edge in occupied:
                if edge & reached:
                    reached |= edge
            if old == reached:
                return below & ~reached

    by_region = {src: defaultdict(int) for src in masks}
    for (src, support), weight in weights.items():
        by_region[src][unconnected(support)] += weight
    return by_region


def verify_box(shape, strengths):
    # The first coordinate is normal to the reflecting plane.
    points = list(product(*(range(n) for n in shape)))
    index = {z: i for i, z in enumerate(points)}
    depth = shape[0] // 2
    require(shape[0] == 2 * depth + 1, "odd thickness")
    reflection = [index[2 * depth - i, j, k] for i, j, k in points]
    full = (1 << len(points)) - 1
    below = sum(1 << a for a, z in enumerate(points) if z[0] < depth)
    plane = sum(1 << a for a, z in enumerate(points) if z[0] == depth)
    edges = []
    for a, z in enumerate(points):
        for axis, d in enumerate(strengths):
            other = list(z)
            other[axis] += 1
            b = index.get(tuple(other))
            if b is not None:
                edges.append((a, b, d))

    @cache
    def spin_sums(region):
        # Independently enumerate all spins on the induced subgraph.
        # Multiplying exp(K sigma_a sigma_b) by d gives d^2 or 1.
        internal = [(pair(a, b), d * d) for a, b, d in edges
                    if not pair(a, b) & ~region]
        totals = {0: 0}
        totals.update({pair(a, b): 0 for a, b in combinations(sites(region), 2)})
        positive = region
        while True:
            w = 1
            for edge, d2 in internal:
                if positive & edge in (0, edge):
                    w *= d2
            for mask in totals:
                totals[mask] += w if positive & mask in (0, mask) else -w
            if not positive:
                break
            positive = (positive - 1) & region
        return totals

    def corr(a, b, region=full):
        sums = spin_sums(region)
        return Fraction(sums[pair(a, b)], sums[0])

    current = enumerate_currents(edges, reflection, below, plane)
    vacuum = current[0]
    total = sum(vacuum.values())
    require(total * (1 << len(points)) == spin_sums(full)[0] * (1 << len(edges)),
            "partition normalization")
    for mask, regions in current.items():
        require(sum(regions.values()) * spin_sums(full)[0] ==
                total * spin_sums(full)[mask], "source normalization")

    cuts = one_edge = inserts = on_plane = strict = exits = 0
    for root in sites(below):
        hit = sum(w for region, w in vacuum.items() if not (1 << root) & region)
        require(Fraction(hit, total) == corr(root, reflection[root]),
                "folded hit probability")
        # Simon-Lieb before summing the far side. Include every lower
        # subset containing the root, even those with holes.
        domain = below
        while domain:
            if domain & (1 << root):
                boundary = [(x, y, Fraction(d * d - 1, d * d + 1))
                            for a, b, d in edges for x, y in ((a, b), (b, a))
                            if (domain >> x) & 1 and not (domain >> y) & 1]
                for target in sites(full & ~below):
                    rhs = sum(corr(root, x, domain) * t * corr(y, target)
                              for x, y, t in boundary)
                    lhs = corr(root, target)
                    require(lhs <= rhs, "finite Simon-Lieb cut")
                    if len(boundary) == 1:
                        require(lhs == rhs > 0, "single bridge factor")
                        one_edge += 1
                    cuts += 1
            domain = (domain - 1) & below

        for x in sites(below):
            both = (1 << root) | (1 << x)
            sourced = current[pair(root, x)]
            inserted = {}
            for region in set(vacuum) | set(sourced):
                if region & both != both:
                    continue
                val = vacuum.get(region, 0) * corr(root, x, region)
                require(val == sourced.get(region, 0), "insertion at fixed U")
                inserted[region] = val
                inserts += 1
            diff = corr(root, x) - corr(root, reflection[x])
            require(sum(inserted.values()) == total * diff > 0,
                    "complement of reflected source weight")
            for a, b, _ in edges:
                if x not in (a, b):
                    continue
                y = b if x == a else a
                lhs = sum(w for region, w in inserted.items() if not (region >> y) & 1)
                rhs = total * diff * corr(y, reflection[y])
                require(0 <= lhs <= rhs, "one-plane exit bound")
                if (plane >> y) & 1:
                    require(lhs == rhs > 0, "plane endpoint")
                    on_plane += 1
                elif 0 < lhs < rhs:
                    strict += 1
                exits += 1
    require(on_plane > 0 and strict > 0, "fixture must distinguish strict and equal exits")
    if shape[1:] == (1, 1):
        require(one_edge > 0, "path must test single-edge equality")
    print(f"{shape} exp(K)={strengths} cuts={cuts} insertions={inserts} "
          f"exits={exits} plane_equalities={on_plane} positive_strict={strict} "
          f"bridge_equalities={one_edge}")


if __name__ == "__main__":
    verify_box((5, 1, 1), (2, 3, 5))
    verify_box((3, 2, 2), (2, 3, 5))
    verify_box((5, 2, 1), (4, 3, 2))
