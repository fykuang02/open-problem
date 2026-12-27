"""Finite consistency checks for the annulus estimate. Python standard library."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import permutations
from math import log, sqrt
from pathlib import Path
from runpy import run_path

derivative = run_path(str(Path(__file__).parent / "cut" / "check.py"))["derivative"]


def annulus(R):
    density, prediction = defaultdict(F), defaultdict(F)
    for n in range(2, 2*R):
        f = min(F(1), F(2*R-n, R))
        for a in range(1, n):
            for u in (1, 2):
                w = [0]*(n+1)
                w[0], w[a], w[n] = u, u, 3
                density[tuple(w)] += f/8
                w[0], w[a], w[n] = 3, u, u
                density[tuple(w)] -= f/8
    actual = derivative(density)
    actual[(1, 2)] += F(1, 8)
    actual[(2, 1)] -= F(1, 8)
    actual = {w: 2*v for w, v in actual.items() if v}

    # Independent expansion into separated currents and two end tensors.
    for m in range(R, 2*R):
        for i, j, s in ((1, 2, 1), (2, 1, -1)):
            prediction[(i,) + (0,)*(m-1) + (j,)] += F(s, 4*R)
        n = m+1
        for a in range(2, n):
            for x, i, j in permutations((1, 2, 3)):
                sign = 1 if (i-x) % 3 == 1 else -1
                for u in (1, 2):
                    for left, mid, right, coeff in ((u, u, 3, 1), (3, u, u, -1)):
                        w = [0]*(n+1)
                        if x == left:
                            w[0], w[1], w[a], w[n] = i, j, mid, right
                            prediction[tuple(w)] += F(sign*coeff, 8*R)
                        if x == right:
                            w[0], w[n-a], w[n-1], w[n] = left, mid, i, j
                            prediction[tuple(w)] -= F(sign*coeff, 8*R)
    assert actual == {w: v for w, v in prediction.items() if v}
    norm2 = sum(v*v for v in actual.values())
    assert norm2 == sum(F(4*m-1, 16*R**2) for m in range(R, 2*R))
    assert sum(v*v for w,v in actual.items() if len(w)-w.count(0) == 2) == F(1, 8*R)
    print(f"R={R:2d}  words={len(actual):5d}  norm^2={norm2}  exact tensor match")


def boxes(d):
    # Place spectator boxes on a d-grid. Count overlaps for all translations
    # permitted by the two localized current factors (interval length 4d).
    most = 0
    for shift in range(-4*d+1, 4*d):
        hits = sum(abs(k*d+shift) < 3*d for k in range(-8, 9))
        most = max(most, hits*hits)
    assert most <= 36
    b = [F(min(i+1, 2*d-1-i), d*d) for i in range(2*d-1)]
    assert sum(b) == 1 and sum(v*v for v in b) <= F(1, d)
    assert sum((x-y)**2 for x,y in zip([0]+b, b+[0])) == F(2, d**3)
    print(f"d={d:3d}  max spectator pairs per shift={most}  triangle checks passed")


def scale(x):
    return sqrt(x*log(x))


if __name__ == "__main__":
    for R in (2, 3, 5, 9, 16):
        annulus(R)
    for d in (2, 7, 31, 128):
        boxes(d)
    for n in range(3, 15):
        x = 10**n
        b = scale(x)
        assert x-4*b >= x/2
        assert 0 < b-scale(x-4*b) <= 8*log(x)
    print("Log-scale descent checked at x=10^3 through 10^14.")
