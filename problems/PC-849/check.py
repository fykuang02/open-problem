"""Exact checks of transfer, resolvent and periodic reflection identities."""
from itertools import product
from fractions import Fraction as F
z = F(9, 4)


def det(w, length):
    if length < 0:
        return F(0)
    a, b = F(1), z
    for x in w:
        a, b = b, z*b - x*a
    return a if length == 0 else b


def transform(x, b):
    return (z*x[0]-b*x[1], x[0])


def check_rows(w):
    x, y = (F(1), F(0)), (F(0), F(1))
    rows = [(x[0], y[0])]
    for j, s in enumerate(w, 1):
        x, y = transform(x, s), transform(y, s)
        for k, (a, b) in enumerate(rows):
            assert abs(a*y[0]-b*x[0]) == abs(det(w[k+2:j], j-k-1))
        rows.append((x[0], y[0]))
        assert x[0] == det(w[1:j], j)
        assert y[0] == -w[0]*det(w[2:j], j-1)


def check_diag(w):
    n = len(w)+1
    for i in range(1, n-1):
        left = det(w[:i-1], i)
        right = det(w[i+1:], n-i-1)
        gl = det(w[:max(0, i-2)], i-1)/left
        gr = det(w[i+2:], n-i-2)/right
        assert left*right*(z-w[i-1]*gl-w[i]*gr) == det(w, n)


def check_reflection(w):
    # All complex numbers below are small Gaussian integers.
    n = len(w)+1
    edges = [1j]+[1 if x == 1 else 1j for x in w]+[1]
    v = [complex(i*i-2, 3*i-1) for i in range(1, n+1)]
    u = [0]+v+[0]+[-x for x in v[::-1]]
    c = edges+edges[::-1]
    out = [c[i-1]*u[i-1]+c[i]*u[(i+1) % len(u)]
           for i in range(len(u))]
    short = [edges[i-1]*u[i-1]+edges[i]*u[i+1] for i in range(1, n+1)]
    assert out == [0]+short+[0]+[-x for x in short[::-1]]


count = 0
for n in range(1, 9):
    for w in product((-1, 1), repeat=n):
        check_rows(w)
        check_diag(w)
        check_reflection(w)
        count += 1
print("Binary words tested:", count)
print("Exact rational transfer rows, pair determinants and diagonal Green formula passed.")
print("Signed odd reflection on periodic symmetric bonds passed.")
