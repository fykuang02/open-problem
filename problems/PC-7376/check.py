"""Absorption probabilities on short wired intervals using ordinary jumps."""
from fractions import Fraction as Q
from sympy import MutableSparseMatrix, Rational


def stabilize(length, count, rate):
    mid = length//2
    initial = (0,)*mid + (count,) + (0,)*mid
    ids = {initial: 0}
    states = [initial]
    a = {}
    terminal = {}
    p = rate/(rate+1)
    for i, v in enumerate(states):
        a[i, i] = 1
        # Active particles have positive counts. -1 denotes a sleeper.
        x = next((j for j in reversed(range(length)) if v[j] > 0), None)
        if x is None:
            terminal[tuple(-k for k in v)] = i
            continue
        sleep = p if v[x] == 1 else Q(0)
        for step, prob in [(0, sleep), (-1, (1-sleep)/2), (1, (1-sleep)/2)]:
            if not prob:
                continue
            b = list(v)
            if step == 0:
                b[x] = -1
            else:
                b[x] -= 1
                y = x+step
                if 0 <= y < length:
                    b[y] = abs(b[y])+1
            u = tuple(b)
            if u not in ids:
                ids[u] = len(states)
                states.append(u)
            key = (ids[u], i)
            a[key] = a.get(key, 0) - Rational(prob.numerator, prob.denominator)
    dim = len(states)
    # The terminal states have no outgoing transitions.
    mat = MutableSparseMatrix(dim, dim, a)
    rhs = MutableSparseMatrix(dim, 1, {(0, 0): 1})
    v = mat.inv(method='DM')*rhs
    law = {w: Q(v[i]) for w, i in terminal.items()}
    assert sum(law.values()) == 1 and min(law.values()) > 0
    return law


def check(length, count, rate):
    mu = stabilize(length, count, rate)
    mid = length//2
    ratios = []
    for w, prob in mu.items():
        for j in range(length-1):
            if w[j] != w[j+1]:
                swap = w[:j]+(w[j+1], w[j])+w[j+2:]
                ratios.append(mu[swap]/prob)
    c = Q(1, 2)/(1+rate)
    print(f"L={length}, n={count}, lambda={rate}, directed swaps={len(ratios)}")
    if length > 1:
        print(f"  min swap ratio={min(ratios)}, lower bound={c}")
        assert min(ratios) >= c
    # The central site is visited even before any flattening.
    for r in range(1, mid+2):
        empty = sum(p for w, p in mu.items() if not any(w[mid-r+1:mid+r]))
        upper = Q(1)/(1+rate*r)
        print(f"  R={r}, empty={empty}, upper bound={upper}")
        assert empty <= upper
        if count == 1 and r == 1 and length == 1:
            assert empty == upper


check(1, 1, Q(1))
check(5, 2, Q(1, 3))
check(5, 3, Q(2))
