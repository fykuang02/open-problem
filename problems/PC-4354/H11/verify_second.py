"""Exact finite checks for SECOND.md. Python 3.10+, standard library only."""

from fractions import Fraction as Q
from itertools import combinations
from math import comb
from pathlib import Path
from runpy import run_path


def require(ok, detail):
    if not ok:
        raise ArithmeticError(detail)


def count_pairs(side):
    # Use a bit for each box, so XOR with a seam toggles both box parities.
    edges = set()
    for row in range(side):
        for column in range(side):
            i = side * row + column
            if column + 1 < side:
                edges.add((1 << i) | (1 << (i + 1)))
            if row + 1 < side:
                edges.add((1 << i) | (1 << (i + side)))
    require(len(edges) == 2 * side * (side - 1), "seam count")
    covers = {}
    for left, right in combinations(edges, 2):
        if not left & right:
            covers.setdefault(left | right, []).append((left, right))
    require(all(len(v) in (1, 2) for v in covers.values()), "cover multiplicity")
    require(sum(len(v) == 2 for v in covers.values()) == (side - 1)**2,
            "ambiguous four-vertex covers")
    pairs = {mask for mask, v in covers.items() if len(v) == 1}
    require(len(pairs) == comb(len(edges), 2) - 8 * (side - 1)**2 + 2,
            "number of allowed pairs")
    levels = [{0}, edges, pairs]
    counts = [[sum((mask ^ e) in target for mask in source for e in edges)
               for target in levels] for source in levels]
    B, P = len(edges), len(pairs)
    require(counts == [[0, B, 0], [B, 0, 2*P], [0, 2*P, 0]], "parity transitions")
    print("PASS open array. Seams", B, "allowed pairs", P, "transitions", counts)
    return B, P


def main():
    joint = run_path(str(Path(__file__).with_name("verify_joint.py")))
    t = Q(2948, 10**6)
    K = Q(34017, 5000)
    a = joint["a"]
    require(a == Q(59, 2) and joint["A"] == Q(162613, 200000), "joint constants")
    derived = joint["edge"](t, False)
    require(derived > K, "edge certificate at the degree-two threshold")
    print("PASS (J5) at", t, "floor(10^9 times edge bound)", (10**9 * derived) // 1)

    side = 6
    V = (side * 8)**2
    B, P = count_pairs(side)
    require((V, B, P) == (2304, 60, 1572), "array dimensions")
    z, w = Q(327, 5000), Q(19, 5000)
    c2 = 64*P*z*w - 32*P*a*w*w - 16*V*t*P*w*w
    c1 = 8*B*z - 4*B*z*z*(a+V*t) + 32*P*w*w*K
    c0 = 4*B*z*z*K - V*t

    # Two degree-at-most-two expressions coincide if they agree at three points.
    for S in (Q(0), Q(1, 2), Q(2)):
        f, d = 4*S, 4*(a*S-K)
        norm = 1+B*f*z*z+P*f*f*w*w
        gain = 2*B*f*z+4*P*f*f*z*w-B*d*z*z-2*P*d*f*w*w
        require(gain-V*t*norm == c2*S*S+c1*S+c0, "polynomial expansion")
    require(10**4*c2 > 11077 and 10**4*c1 > -9207 and 10**4*c0 > 1916,
            "coefficient comparison for S >= 0")
    margin = 4*11077*1916-9207**2
    require(margin == 125279 and margin > 0, "negative discriminant")
    require(t-joint["A"] == -Q(810117, 10**6), "final comparison")
    print("PASS degree-two test. Minus discriminant", margin, "target", t-joint["A"])


if __name__ == "__main__":
    main()
