"""Check every integer recoupling block in exact algebraic arithmetic."""
from itertools import product
from math import prod, atan, pi
from functools import cache
from sympy import QQ, sqrt

A = QQ.algebraic_field(sqrt(2+sqrt(2)))
q = A.unit
one = A.one
Q = [A.zero, one]
for _ in range(7):
    Q.append(q*Q[-1]-Q[-2])
assert not Q[8]


def fac(n):
    assert 0 <= n <= 8
    return prod(Q[1:n+1], start=one)


def triangle(x, y, z):
    return prod((fac(x+y+z-2*t) for t in (x, y, z)), start=one)/fac(x+y+z+1)


def ok(a, b, c):
    return abs(a-b) <= c <= min(a+b, 6-a-b)


@cache
def coeff(a, b, c, j):
    # F = S * sqrt(D), common phase omitted.
    p = (a+1+b, b+1+c, 2+j, a+c+j)
    t = (a+c+2, a+b+j+1, 1+b+c+j)
    d = (triangle(a, 1, b)*triangle(b, 1, c)*triangle(1, 1, j)*
         triangle(a, c, j)*Q[2*b+1]*Q[2*j+1])
    s = A.zero
    for z in range(max(p), min(t)+1):
        denom = prod([fac(z-r) for r in p]+[fac(r-z) for r in t], start=one)
        s += (-1)**z*fac(z+1)/denom
    return s, d


def sign(a, b):
    return -1 if (a, b) in {(0, 1), (3, 2), (2, 2)} else 1


def flip(a, parity):
    return 3-a if (a in (1, 2)) == bool(parity) else a


blocks = columns = 0
for a, c, i in product(range(4), range(4), range(2)):
    mid = [b for b in range(4) if ok(a, 1, b) and ok(b, 1, c)]
    if not mid:
        continue
    blocks += 1
    u, w = flip(a, i), flip(c, i)
    assert {flip(b, 1-i) for b in mid} == {
        v for v in range(4) if ok(u, 1, v) and ok(v, 1, w)}
    for j, k in enumerate((0, 2, 1)):
        assert ok(a, c, j) == ok(u, w, k)
        if not ok(a, c, j):
            continue
        columns += 1
        norm = A.zero
        for b in mid:
            s, d = coeff(a, b, c, j)
            t, e = coeff(u, flip(b, 1-i), w, k)
            norm += s*s*d
            assert s*s*d == t*t*e
            # All radicals in D are positive. Compare signs by exact
            # algebraic sign evaluation in the selected real embedding.
            assert s and t
            ratio_sign = bool(A.to_sympy(s*t*sign(a, b)*sign(b, c)) > 0)
            if b == mid[0]:
                column_sign = ratio_sign
            assert ratio_sign == column_sign
        assert norm == one
print('exact blocks', blocks, 'normalized columns', columns)


def dual(path):
    return tuple(flip(a, i % 2) for i, a in enumerate(path))


def phase(path):
    return prod(sign(a, b) for a, b in zip(path, shift(path)))


def shift(path):
    return path[1:]+path[:1]


def reverse(path):
    return tuple(3-a for a in path)


def paths(n, path=()):
    if len(path) == n:
        if ok(path[-1], 1, path[0]):
            yield path
        return
    for a in range(4):
        if not path or ok(path[-1], 1, a):
            yield from paths(n, path+(a,))


for n in [4, 6, 8, 10]:
    count = 0
    for p in paths(n):
        count += 1
        assert dual(dual(p)) == p
        assert shift(dual(p)) == reverse(dual(shift(p)))
        assert phase(p) == phase(shift(p)) == phase(reverse(p)) == phase(dual(p))
    print('N', n, 'paths', count, 'translation and involution passed')
assert abs(atan(2**0.5) + atan(2**-0.5) - pi/2) < 1e-14
