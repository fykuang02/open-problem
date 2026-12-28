"""Exact small-circuit checks. One layer of time, two possible brick parities."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product


def bonds(t):
    return [i for i in range(-6, 6) if i % 2 == t % 2]


def update(table, i, eps, dual=False):
    out = defaultdict(Q)
    for s, w in table.items():
        bits = (i in s, i+1 in s)
        if bits == (False, False) or (dual and all(bits)):
            out[s] += w
            continue
        base = s - {i, i+1}
        # Forward sets are occupied. Dual sets are required empty.
        choices = [(set(), 1), ({i, i+1}, 4)] if dual else [
            ({i}, 1), ({i+1}, 1), ({i, i+1}, 3)]
        out[s] += w*eps
        for pair, mult in choices:
            out[base | pair] += w*(1-eps)*Q(mult, 5)
    return {s: w for s, w in out.items() if w}


def compare(eps):
    t = 6
    table = {frozenset({0}): Q(1)}
    for j in range(1, t+1):
        for i in bonds(j):
            table = update(table, i, eps)
    assert sum(table.values()) == 1
    # Even cuts in the causal range. Boundary sites outside the cone are vacuum.
    for x in range(-6, 7, 2):
        dual = {frozenset(range(x+1, 7)): Q(1)}
        for j in range(t, 0, -1):
            for i in bonds(j):
                dual = update(dual, i, eps, True)
        lhs = sum(w for s, w in table.items() if max(s) <= x)
        assert lhs == sum(w for s, w in dual.items() if 0 not in s)
    z = Q(11, 10)
    rounded = sum(w*z**(2*((max(s)+1)//2)) for s, w in table.items())
    if not eps:
        assert rounded == ((4*z+1/z)/5)**t
    print(f"Haar plus identity weight {eps}, 7 CDF cuts, rounded transform {rounded}")


def haar_walls():
    peak = Q(0)
    for m in (3, 5, 7):
        for gaps in product((2, 4), repeat=m-1):
            walls = [0]
            for gap in gaps:
                walls.append(walls[-1]+gap)
            value = Q(0)
            for signs in product((-1, 1), repeat=m):
                live = set()
                for x, dx in zip(walls, signs):
                    live ^= {x+dx}
                assert len(live) % 2 == 1
                value += Q(2, 5)**m * Q(2)**(-min(live))
            assert value <= Q(4, 5)**(m-1)
            peak = max(peak, value)
    print("max weighted column for 3,5,7 Haar walls =", peak)


if __name__ == "__main__":
    compare(Q(0))
    compare(Q(1, 100))
    haar_walls()
    p = Q(1, 4)
    r = p/(1-p)
    assert p/r + (1-p)*r == 1 and 2*r < 1
    print("vacancy factor =", r)
