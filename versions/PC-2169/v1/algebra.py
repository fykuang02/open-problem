"""Exact finite-spin checks. All coefficients use the S=sigma/2 basis."""
from itertools import combinations, permutations, product
from fractions import Fraction as F
from collections import defaultdict


def eps(a, b):
    assert a != b
    return 1 if (b-a) % 3 == 1 else -1


def add(poly, word, value):
    assert len({i for i, a in word}) == len(word)
    poly[tuple(sorted(word))] += value


def cross(poly, i, j, a, value, extra=()):
    b, c = a % 3+1, (a+1) % 3+1
    add(poly, ((i, b), (j, c))+extra, value)
    add(poly, ((i, c), (j, b))+extra, -value)


def cross_cross(poly, i, j, k, spectator, value):
    # ((S_i x S_j) x S_k)^3 S_spectator^2
    cross(poly, i, j, 1, value, ((k, 2), (spectator, 2)))
    cross(poly, i, j, 2, -value, ((k, 1), (spectator, 2)))


def commute(poly, bonds):
    """Compute i[H,A] by Pauli multiplication at the two ends of each bond."""
    out = defaultdict(F)
    for word, val in poly.items():
        for i, j, h in bonds:
            if not any(x == i or x == j for x, _ in word):
                continue
            for a in (1, 2, 3):
                w = dict(word)
                z, phase = val*h, 0
                for x in (i, j):
                    b = w.pop(x, 0)
                    if b == 0:
                        w[x] = a
                    elif b == a:
                        z /= 4
                    else:
                        phase += eps(a, b)
                        z /= 2
                        w[x] = 6-a-b
                if phase % 2:
                    # i times the difference of an imaginary coefficient
                    # and its conjugate. The only odd phases here are +/-1.
                    add(out, tuple(w.items()), -2*phase*z)
    return out


def compare(actual, expected):
    keys = set(actual) | set(expected)
    for word in keys:
        assert actual[word] == expected[word], (word, actual[word], expected[word])
    return sum(actual[w] != 0 for w in keys)


def run(n, q):
    # q=exp(-2*kappa). q=0 is the nearest-neighbor limit.
    def h(a):
        return (1-q)**2*q**(a-1)/(1-q**a)**2

    def w(a):
        assert a
        return (1 if a > 0 else -1)*(1+q**abs(a))/(1-q**abs(a))

    sites = range(n)
    bonds = [(i, j, h(j-i)) for i, j in combinations(sites, 2)]
    counts = []
    for mode in ("yangian", "cut", "current"):
        def f(a):
            if mode == "yangian":
                return w(a)
            if mode == "cut":
                return w(a)-1+F(max(0, n-2*a+2), n)
            return a*h(a)

        A, B = defaultdict(F), defaultdict(F)
        for i, j, hij in bonds:
            cross(A, i, j, 3, f(j-i))
            add(B, ((i, 3),), hij*f(j-i)/2)
            add(B, ((j, 3),), -hij*f(j-i)/2)
        if mode != "yangian":
            for i, j, k in combinations(sites, 3):
                a, b, c = j-i, k-j, k-i
                common = h(c)*(f(a)+f(b))
                x = h(a)*(f(c)-f(b))+common
                y = h(b)*(f(c)-f(a))+common
                for v in (1, 2, 3):
                    add(B, ((i, 3), (j, v), (k, v)), x)
                    add(B, ((j, 3), (k, v), (i, v)), y-x)
                    add(B, ((k, 3), (i, v), (j, v)), -y)
        counts.append(compare(commute(A, bonds), B))

    # Use a symmetric weight which also depends on absolute position.
    # This tests the cancellation for nonconstant cutoffs before a Taylor step.
    def phi(i, j, k):
        return F((i+j+k+1)**2 + i*j*k, 1 + (i-j)**2+(j-k)**2+(k-i)**2)

    T, D = defaultdict(F), defaultdict(F)
    for i, j, k in permutations(sites, 3):
        g = phi(i, j, k)
        add(T, ((i, 1), (j, 2), (k, 2)), g*w(j-i))
        factor = h(abs(j-i))*g*(2*w(j-i)+w(k-i)-w(k-j))/4
        add(D, ((i, 3), (k, 2)), factor)

    for u, v, y in combinations(sites, 3):
        for k in sites:
            if k in (u, v, y):
                continue
            a, b = v-u, y-v
            p = phi(v, y, k)-phi(u, y, k)
            s = phi(u, v, k)-phi(u, y, k)
            cross_cross(D, u, v, y, k, h(a)*w(b)*p)
            cross_cross(D, v, y, u, k, h(b)*w(a)*s)
            cross_cross(D, y, u, v, k, h(a+b)*(w(a)*s+w(b)*p))

    for i, j, h0 in bonds:
        for y, z in permutations((k for k in sites if k != i and k != j), 2):
            cross(D, i, j, 2, h0*w(z-y)*(phi(j, y, z)-phi(i, y, z)),
                  ((y, 1), (z, 2)))
    counts.append(compare(commute(T, bonds), D))

    # For nonzero q check the hyperbolic identity used in the contraction.
    if q:
        for x, r in product(range(-8, 9), repeat=2):
            if x*r*(x-r):
                assert h(abs(r))*(w(x)-w(x-r)) == -h(abs(x))*(w(r)+w(x-r))
    print("sites", n, "q", q, "nonzero words after commutation", *counts)


if __name__ == "__main__":
    for size in (4, 7, 9):
        for nome in (F(0), F(1, 3), F(4, 5)):
            run(size, nome)
