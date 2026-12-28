"""Finite diagnostics for PC-90008. Python 3.10+, standard library."""
from fractions import Fraction as F
from itertools import product, permutations
from math import cos, sin, hypot
from random import Random

rng = Random(90008)


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def rotate(a, i, c, s):
    r, t = a[i-1], a[i]
    a[i-1] = [c*x+s*y for x, y in zip(r, t)]
    a[i] = [c*y-s*x for x, y in zip(r, t)]


def schedule(n):
    a = eye(n)
    for _ in range(6*n*n):
        i, t = rng.randrange(1, n), rng.random()*6
        rotate(a, i, cos(t), sin(t))
    layers = [[] for _ in range(2*n)]
    for j in range(n-1):
        for i in range(n-1, j, -1):
            layers[n-1-i+2*j].append((i, j))
    for layer in layers:
        used = set()
        spin_cells = [set(), set()]
        for i, j in layer:
            assert used.isdisjoint({i-1, i})
            used.update((i-1, i))
            cell = {(i-1)//2, i//2}
            sublayer = spin_cells[min(cell) % 2]
            assert sublayer.isdisjoint(cell)
            sublayer.update(cell)
            x, y = a[i-1][j], a[i][j]
            norm = hypot(x, y)
            if norm:
                rotate(a, i, x/norm, y/norm)
    assert all(abs(a[i][j]-(i == j)) < 1e-11 for i in range(n) for j in range(n))


def balance(m, b):
    values = [rng.randrange(101) for _ in range(m)]
    r = m//b
    sums = [sum(sorted(values[:r*b])[a::r]) for a in range(r)]
    assert max(sums)-min(sums) <= 100
    for v in sums:
        assert abs(F(v, b)-F(sum(values), m)) <= F(100, b) + F(100*(m % b), r*b)


def plus(a, b, s=1):
    return [[x+s*y for x, y in zip(u, v)] for u, v in zip(a, b)]


def mm(a, b):
    return [[sum(x*y for x, y in zip(r, c)) for c in zip(*b)] for r in a]


def frob2(a):
    return sum(x*x for row in a for x in row)


def det(a):
    n = len(a)
    if n == 0:
        return 1
    return sum((-1)**j*a[0][j]*det([r[:j]+r[j+1:] for r in a[1:]]) for j in range(n))


def solve(a, b):
    a = [list(map(F, x+y)) for x, y in zip(a, b)]
    for j in range(len(a)):
        k = next(k for k in range(j, len(a)) if a[k][j])
        a[j], a[k] = a[k], a[j]
        a[j] = [x/a[j][j] for x in a[j]]
        for i in range(len(a)):
            if i != j:
                a[i] = [x-a[i][j]*y for x, y in zip(a[i], a[j])]
    return [r[len(a):] for r in a]


def verify(r, k):
    assert mm(r, list(zip(*r))) == eye(len(r))
    n = len(r)
    c, e = [row[:k] for row in r[k:]], [row[k:] for row in r[k:]]
    total, zeros = 0, 0
    errors = [0]*6
    for x in product((-1, 1), repeat=k):
        top = [[-s*v for v in row] for s, row in zip(x, r)]
        p, q = [row[:k] for row in top], [row[k:] for row in top]
        a = plus(eye(k), p, -1)
        weight = F(det(a), 2**k)
        assert weight >= 0
        if weight == 0:
            zeros += 1
            continue
        total += weight
        target = plus(e, mm(c, solve(a, q)))
        assert mm(target, list(zip(*target))) == eye(n-k)
        approx, acc, power = e, [[0]*(n-k) for _ in range(n-k)], q
        for j in range(len(errors)):
            acc = plus(acc, approx)
            errors[j] += weight*frob2(plus(target, acc, -F(1, j+1)))
            approx = plus(approx, mm(c, power))
            power = mm(p, power)
    assert total == 1
    assert all(t*(j+1) <= k for j, t in enumerate(errors))
    return zeros


for n in range(2, 50, 2):
    schedule(n)
print("Rotation elimination and two spin sublayers passed for 24 even dimensions through 48.")
for m in range(2, 81):
    for b in range(1, m+1):
        balance(m, b)
print("Entropy balancing passed for all 3239 size pairs with 2 <= m <= 80.")
matrices = [list(p) for p in permutations(eye(4))]
for _ in range(6):
    a = eye(4)
    for _ in range(8):
        rotate(a, rng.randrange(1, 4), F(3, 5), F(4, 5))
    matrices.append(a)
zero = sum(verify(a, k) for a in matrices for k in range(1, 4))
assert zero > 0
print(f"Exact transfer averages passed for 30 orthogonal matrices, k=1,2,3 and L=1,...,6.")
print(f"Zero-probability records omitted before inversion: {zero}.")
print("Finite checks only. The asymptotic estimates are analytic.")
