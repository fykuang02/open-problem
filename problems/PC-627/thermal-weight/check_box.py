"""Finite checks for the spin normalization, two-plane cut and local tilt.

Place next to check.py. Invoke with python -I -B -OO check_box.py.
All weights and comparisons here are exact.
"""
from collections import defaultdict
from fractions import Fraction
from itertools import product, combinations
from pathlib import Path
import runpy


def need(ok, label):
    if not ok:
        raise ArithmeticError(label)


def ht_reference(edges):
    """High-temperature expansion sorted by odd set. exp(2K) is a/b."""
    totals = defaultdict(int)
    for mask in range(1 << len(edges)):
        odd = set()
        mass = 1
        for i, (u, v, a, b) in enumerate(edges):
            if mask & (1 << i):
                mass *= a - b
                odd.symmetric_difference_update((u, v))
            else:
                mass *= a + b
        totals[frozenset(odd)] += mass
    partition = totals[frozenset()]

    def moment(*sites):
        odd = frozenset(u for u in sites if sites.count(u) % 2)
        return Fraction(totals[odd], partition)

    return moment


def check_pairs(graph):
    # The reference calculation does not enumerate spins or currents.
    n = 7
    edges = [(i, (i+1) % n, i+4, i+1) for i in range(n)] + [(2, 6, 7, 5), (0, 3, 8, 7)]
    moment = ht_reference(edges)
    model = graph(n, edges)
    sites = range(n)
    chi = [sum(moment(x, y) for y in sites) for x in sites]
    need(model.s == chi, "row sums")
    for a, b in combinations(sites, 2):
        R = [[moment(a, b, u, v) - moment(a, b)*moment(u, v)
              for v in sites] for u in sites]
        total = sum(map(sum, R))
        for left, right in ((a, b), (b, a)):
            mass, joint = model.law(left, right)
            need(2*mass*chi[a]*chi[b] == total, "root mass")
            need(all(joint[i][j]*total == R[i][j] for i in sites for j in sites),
                 "ordered sink probabilities")
    print("high-temperature expansion: 42 ordered root pairs, 2058 joint entries")


def exact_tilt(weights, m):
    # K = J log(2)/2 on a free cube with two square layers.
    # Multiply lower-square couplings by m. Each square has two edges
    # in each direction and the layers have four matching vertical pairs.
    square = list(product((-1, 1), repeat=4))

    def within(z):
        return (weights[0]*(z[0]*z[1]+z[2]*z[3])
                + weights[1]*(z[0]*z[2]+z[1]*z[3]))

    partition, obs, local, joint = [Fraction(0)] * 4
    for a, b in product(square, repeat=2):
        score = m*within(a) + within(b) + weights[2]*sum(v*w for v, w in zip(a, b))
        need(score % 2 == 0, "integer score")
        mass = Fraction(2)**(score//2)
        # Drop the fixed diagonal in |Q|Y^2 and the overall log(2)/2 in E.
        pair = 2*sum(u*v for u, v in combinations(a, 2))
        tilted = m*within(a)
        partition += mass
        obs += mass*pair
        local += mass*tilted
        joint += mass*pair*tilted
    return partition*joint - obs*local


def check_tilt():
    for weights in [(1, 2, 1), (2, 1, 3), (1, 1, 1)]:
        ref = [exact_tilt(weights, 2**k) for k in range(6)]
        need(min(ref) > 0, "tilt positivity")
        for a, b, c in combinations(range(6), 3):
            need(ref[b]**(c-a) <= ref[a]**(c-b)*ref[c]**(b-a), "tilt convexity")
        if weights == (1, 1, 1):
            need(ref[1] / ref[0] == Fraction(184183, 24750), "tilt ratio")
    print("centered tilt: 60 exact secant tests")


def residual(matrix, sites, coeff):
    # Solve normal equations over Q to compute the residual exactly.
    idx = range(len(matrix))
    scores = [sum(matrix[i][j]*coeff[j] for j in idx) for i in idx]
    variance = sum(coeff[j]*scores[j] for j in idx)
    rows = [[matrix[i][k] for k in sites] + [scores[i]] for i in sites]
    for i in range(len(sites)):
        pivot = rows[i][i]
        need(pivot > 0, "invertible predictor")
        rows[i] = [v/pivot for v in rows[i]]
        for j in range(len(sites)):
            if j != i:
                rows[j] = [x-y*rows[j][i] for x, y in zip(rows[j], rows[i])]
    return variance, variance-sum(scores[j]*row[-1] for j, row in zip(sites, rows))


def check_prediction():
    # Free 2 x 5 rectangle. Cut both margins incident to the observed rows.
    edges = [(2*i, 2*i+1, 5, 3) for i in range(5)] + [(i, i+2, 6, 5) for i in range(8)]
    before = ht_reference(edges)
    after = ht_reference([e for e in edges if e[1]-e[0] == 1 or 2 <= e[0] <= 5])
    c1 = [[before(a, b) for a in range(10)] for b in range(10)]
    c2 = [[after(a, b) for a in range(10)] for b in range(10)]
    sites = [2, 3, 6, 7]
    count = 0
    for u, v in product(range(-4, 5), repeat=2):
        if not (u or v):
            continue
        coeff = [0]*4 + [u, v] + [0]*4
        v0, r0 = residual(c1, sites, coeff)
        v1, r1 = residual(c2, sites, coeff)
        need(r0 <= r1 <= v1, "residual ordering")
        need(v0-v1 <= v0-r0, "projection loss")
        count += 1
    print("projection and simultaneous cut:", count, "signed tests")


if __name__ == "__main__":
    check_pairs(runpy.run_path(str(Path(__file__).with_name("check.py")))["Graph"])
    check_tilt()
    check_prediction()
