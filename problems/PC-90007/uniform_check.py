"""Exact finite counts and rational bounds for uniform.md.

Run with Python 3.9+ and no dependencies: python -I -B uniform_check.py
The small walks are on the integer lift, valid for even rings of size >=16.
"""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import accumulate, permutations, product
from math import factorial, prod


def configurations(k, closed):
    """Enumerate rank chambers and spatial words, including all designated sides."""
    orderings = permutations(range(k) if closed else range(1, k + 1))
    for perm in orderings:
        if closed:
            times = (*perm, perm[0])
            prev = (perm[-1], *perm[:-1])
            turns = sum((a-b)*(c-b) > 0 for a, b, c in zip(prev, perm, times[1:]))
            assert turns % 2 == 0
            weight = 2**(turns // 2)
        else:
            times = (0, *perm, 0)
            turns = sum((a-b)*(c-b) > 0 for a, b, c in zip(times, times[1:], times[2:]))
            assert turns % 2 == 1
            weight = 2 if turns == 1 else 3*2**((turns - 1) // 2)

        spans = [set(range(min(a, b), max(a, b))) for a, b in zip(times, times[1:])]
        density = [sum(j in span for span in spans) for j in range(max(times))]
        assert all(d > 0 and d % 2 == 0 for d in density)
        cost = Q(weight, prod(density))
        duration = sum(Q(1, density[j]) for j in spans[0])

        for steps in product((-1, 1), repeat=k):
            sites = list(accumulate(steps, initial=0))
            if closed:
                if sites.pop() != 0:
                    continue
            occupied = defaultdict(set)
            for x, span in zip(sites, spans):
                if occupied[x] & span:
                    break
                occupied[x].update(span)
            else:
                sides = [
                    sum(bool(span - occupied[x+d]) for d in (-1, 1))
                    for x, span in zip(sites, spans)
                ]
                slots = sum(sides)
                anchors = sides[0] if closed else slots
                if anchors:
                    yield slots, anchors*cost, duration


def count(k, closed=False):
    coeff = defaultdict(Q)
    constant = defaultdict(Q)
    for slots, cost, duration in configurations(k, closed):
        coeff[slots] += cost
        if closed:
            constant[slots] += duration*cost
    return dict(sorted(coeff.items())), dict(sorted(constant.items()))


def evaluate(poly, z):
    return sum(c*z**s for s, c in poly.items())


def arc_tail(q, k):
    """Sum of (n+1) q^n for n>=k."""
    return q**k*(k+1-k*q)/(1-q)**2


def loop_tail(q, k, beta):
    """Sum of q^n ((n-1)/2 + beta*ell) for even n>=k."""
    assert k % 2 == 0
    a = q**k / (1 - q**2)
    return a*(Q(k-1, 2) + q**2/(1-q**2)), beta*a


def check():
    arcs = {k: count(k)[0] for k in range(1, 7)}
    loops = {k: count(k, True) for k in (2, 4)}
    assert arcs == {
        1: {2: 4},
        2: {5: 10},
        3: {5: Q(15, 2), 6: 12, 7: 14},
        4: {7: 42, 8: 8, 9: 45},
        5: {6: Q(9, 2), 7: Q(21, 2), 8: 30, 9: Q(315, 2), 10: 40, 11: 77},
        6: {8: 3, 9: Q(7533, 64), 10: Q(1575, 32), 11: Q(8437, 16), 12: 48, 13: Q(403, 2)},
    }
    assert loops == {2: ({2: 4}, {2: 2}), 4: ({6: 12}, {6: 10})}
    for k, poly in arcs.items():
        print("arc", k, " ".join(f"{c} z^{s}" for s, c in poly.items()))
    for k, (linear, constant) in loops.items():
        print("loop", k, " ".join(
            f"({c} beta*ell + {constant[s]}) z^{s}" for s, c in linear.items()
        ))

    z = Q("1.285")
    exp_upper = sum(Q(1, 4**k * factorial(k)) for k in range(6))
    exp_upper += Q(1, 4**6 * factorial(6)) / (1 - Q(1, 28))
    assert exp_upper < z
    lo, hi = Q("1.414"), Q("1.415")
    assert lo**2 < 2 < hi**2
    eps = (hi-1)/(hi+1)
    for simple in (False, True):
        if simple:
            beta, k0, j0 = Q(26), 3, 4
            q, qc = Q(".307"), Q(".36")
            central, scale, lc = Q(1, 2), Q(".90"), Q(5, 32)
        else:
            beta, k0, j0 = Q("19.5"), 7, 6
            q, qc = Q(".41"), Q(".48")
            central, scale, lc = Q(5, 16), Q(".56"), Q(1, 8)
        assert 2*(1+hi)*z**2/beta < q < 1
        assert 4*hi*z**2/beta < qc < Q(1, 2)
        assert 3*z**2/(2*lo) * central * (1+eps**k0) < scale

        short = sum(evaluate(arcs[k], z)/beta**k for k in range(1, k0))
        long = scale*arc_tail(q, k0)
        lc0 = sum(evaluate(loops[k][1], z)/beta**k for k in range(2, j0, 2))
        lc1 = sum(evaluate(loops[k][0], z)/beta**(k-1) for k in range(2, j0, 2))
        tc0, tc1 = (lc*t for t in loop_tail(qc, j0, beta))
        if not simple:
            assert short < Q(".460") and long < Q(".017")
            assert lc0 < Q(".009") and lc1 < Q(".347")
            assert tc0 < Q(".006") and tc1 < Q(".040")
        intercept, slope = short + long + lc0 + tc0, lc1 + tc1
        assert intercept < (Q(".483") if simple else Q(".492"))
        assert slope < (Q(".333") if simple else Q(".387"))
        print("beta", beta)
        for label, val in [("short arcs", short), ("arc tail", long),
                           ("short loops const", lc0), ("short loops slope", lc1),
                           ("loop tail const", tc0), ("loop tail slope", tc1),
                           ("total const", intercept), ("total slope", slope)]:
            print(f"  {label:20} {float(val):.10f}")
    print("All rational checks passed.")


if __name__ == "__main__":
    assert __debug__
    check()
