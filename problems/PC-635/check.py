"""Exact bond and Wick checks for the two-score expansion."""
from fractions import Fraction as F
from itertools import product


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def scale(a, k):
    return tuple(k*x for x in a)


def score(a, b, x, y):
    v = sub(a, b)
    return (-F(dot(v, v)*(dot(x, x)+dot(y, y)), 2)
            + dot(v, sub(scale(y, dot(a, x)), scale(x, dot(b, y)))))


points = list(product(range(-2, 3), repeat=2))
count = 0
for a, b in product(points, repeat=2):
    v = sub(a, b)
    p = -F(dot(v, sub(scale(a, dot(a, a)), scale(b, dot(b, b)))), 2)
    h = score(a, b, a, b)
    assert 4*p-h == -F(3, 2)*(dot(a, a)-dot(b, b))**2
    # A unit input in one first-site or second-site coordinate
    # gives the diagonal contraction. Identical inputs give the
    # diagonal plus the cross contraction.
    zero = (0, 0)
    unit = [(1, 0), (0, 1)]
    diagonal = sum(score(a,b,x,zero)+score(a,b,zero,x) for x in unit)
    cross = sum(score(a,b,x,x) for x in unit)-diagonal
    assert (diagonal, cross) == (-2*dot(v,v), dot(v,v))
    # Integrate b' after removing the Gaussian factor, then c'.
    # Cubic coefficient in c' is P+(P-H)/3.
    assert (p+(p-h)/3)/4 == -F(1, 8)*(dot(a, a)-dot(b, b))**2
    count += 1
print("Bond contractions and quartic correction:", count)
for d in range(3, 101):
    u = F(37, 100)
    v = u-F(1, 2*d)
    p0, h0 = -u, -2*u+v
    assert -(2*p0-h0)/2 == v/2
    assert u*v-u*u == -u/(2*d)
print("Variance and magnetization identities: dimensions 3 through 100")
