"""Independent checks of the analytic charge and elementary comparison constants."""
from fractions import Fraction as F
from itertools import combinations
from math import factorial

import numpy as np


def comm(a, b):
    return a @ b - b @ a


def check_divergence():
    # Use 4 h and 4 B throughout. Check the resulting polynomial of degree <= 3.
    z2 = np.diag([-1, 1])
    t = np.zeros((4, 4), dtype=np.int64)
    t[1, 2] = t[2, 1] = 1
    eye = np.eye(2, dtype=np.int64)
    for v in (-2, -1, 0, 1):
        h4 = 4*t + v*np.kron(z2, z2)
        b4 = (4+v*v)*t + 2*v*np.kron(z2, z2)
        a, b = np.kron(h4, eye), np.kron(eye, h4)
        expect = 16*(np.kron(eye, b4)-np.kron(b4, eye))
        assert np.array_equal(comm(a+b, comm(a, b)), expect)
    print("XXZ local divergence polynomial through degree 3 verified")


def check_squeezing(r):
    length = 17
    for number in range(1, 5):
        states = [x for x in combinations(range(length), number)
                  if all(j-i > r for i, j in zip(x, x[1:]))]
        for x in states:
            y = tuple(v-r*i for i, v in enumerate(x))
            # Compare N minus legal creations with gap counts. Missing end
            # sites correct the size of the union of exclusion intervals.
            diag = number-sum(all(abs(u-i) > r for i in x) for u in range(length))
            formula = (2*r+2)*number-length
            formula += sum(-max(0, 2*r+1-j+i) for i, j in zip(x, x[1:]))
            formula -= max(0, r-x[0]) + max(0, x[-1]+r-length+1)
            assert diag == formula
            for k, old in enumerate(x):
                for d in range(-r, r+1):
                    if d == 0:
                        continue
                    u = old+d
                    legal = (0 <= u < length and
                             all(abs(v-u) > r for v in x if v != old))
                    s = y[k]+d
                    squeezed = (0 <= s < length-r*(number-1) and
                                all((i-k)*(v-s) > 0 for i, v in enumerate(y) if i != k))
                    assert legal == squeezed
    print(f"R={r} open-chain squeezing, L={length}, N=1..4 verified")


def check_witness():
    states = list(combinations(range(7), 2))
    k = np.zeros((len(states), len(states)), dtype=np.int64)
    q = np.zeros_like(k)  # Q/i, only right moves of length two are needed
    for j, x in enumerate(states):
        for v in x:
            if v+2 >= 7 or v+2 in x:
                continue
            i = states.index(tuple(sorted(set(x)-{v} | {v+2})))
            k[i, j] = int(v+1 not in x)
            q[i, j] = 2*int(v+1 in x)-1
    assert comm(k, q)[states.index((1, 4)), states.index((0, 1))] == 1
    print("R=2 obstruction, isolated two-particle matrix element divided by i = 1")


def curvature_and_time():
    # For each radius, bracket q and evaluate the exact variance formula
    # by bounding the positive sums and then subtracting.
    for r, a, b in [(1, 763, 765), (2, 1666, 1669)]:
        lo, hi = F(0), F(1)
        for _ in range(64):
            m = (lo+hi)/2
            if m + m**(r+1) < 1:
                lo = m
            else:
                hi = m

        def sums(q):
            vel = sum(i*i*q**i for i in range(1, r+1))
            mean = sum(i*q**i for i in range(1, r+1))
            second = sum(i*j*q**max(i, j)
                         for i in range(1, r+1) for j in range(1, r+1))
            triple = sum(q**g*(2*i-g)**2 for g in range(r+1, 2*r+1)
                         for i in range(g-r, r+1))
            return vel, mean, 2*second+triple
        v, f, h = sums(lo)
        V, F1, H = sums(hi)
        assert F(a, 1000) < (h-2*F1**2)/V <= (H-2*f**2)/v < F(b, 1000)
        print(f"R={r} normalized squared force in ({a}/1000, {b}/1000)")
    assert F(1669, 763) < F(9, 4)
    # Upper bound for Gamma(3,1/2) mass outside [1,18].
    def exp_lower(x):
        return sum(F(x)**k/factorial(k) for k in range(40))
    # exp(-1/2) is bounded below by its odd Taylor sum.
    early = 1-F(13, 8)*sum(F(-1, 2)**k/factorial(k) for k in range(10))
    late = F(101, 2)/exp_lower(9)
    assert early+late < F(21, 1000)
    assert F(1, 30)-F(21, 1000) > F(1, 100)
    print("Gamma mass outside [1,18] below 0.021")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check_divergence()
    check_squeezing(1)
    check_squeezing(2)
    check_witness()
    curvature_and_time()
