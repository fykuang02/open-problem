"""Exact two-Pauli phase checks and finite cut tests, standard library."""
from fractions import Fraction
from itertools import product
from math import log, sin
import cmath

# Group bits are X, Z, reflection. Products are XOR.
G = range(8)
K = range(4)
I = (0, 0, 0)


def rev(g):
    return (g >> 2) & 1


def sign(g):
    return 1-2*rev(g)


def v(g):
    return (g & 1, (g >> 1) & 1, 0)


def times(p, q):
    # (-1)^s X^x Z^z
    x, z, s = p
    a, b, t = q
    return x ^ a, z ^ b, s ^ t ^ (z*a)


def adjoint(p):
    x, z, s = p
    return x, z, s ^ (x*z)


def conj(p, q):
    return times(times(p, q), adjoint(p))


def beta(g, pair):
    left, right = pair
    pair = (left, conj(v(g), right))
    return pair[::-1] if rev(g) else pair


def normalizer(g, h):
    # Move the two swaps through the product defining u(g,h).
    if not rev(h):
        return I, I
    pair = (adjoint(v(g)), v(g))
    return pair[::-1] if rev(g) else pair


def cocycle(g, h, k):
    transported = beta(g, normalizer(h, k))
    phases = []
    for i in (0, 1):
        a = times(transported[i], normalizer(g, h ^ k)[i])
        b = times(normalizer(g, h)[i], normalizer(g ^ h, k)[i])
        diff = times(a, adjoint(b))
        assert diff[:2] == (0, 0)
        phases.append(diff[2])
    assert phases[0] == phases[1]
    return phases[1]


def test_finite_group():
    phases = {t: cocycle(*t) for t in product(G, repeat=3)}
    for g, h in product(K, repeat=2):
        assert phases[g, h, 4] == (((g >> 1) & 1)*(h & 1))
        assert phases[4, g, h] == phases[g, 4, h] == 0
        assert all(phases[g, h, k] == 0 for k in K)
    assert phases[1, 2, 4] != phases[2, 1, 4]
    print("512 Pauli triples. Fixed-site commutator = -1.")
    # Gauge rotate by phases in Z/34. Choose non-real phases to test the twist.
    def z(g, h):
        return (g*h*(g+3*h+1)) % 34

    for gauge in (0, 1):
        a = {}
        for g, h, k in product(G, repeat=3):
            cob = sign(g)*z(h, k)+z(g, h ^ k)-z(g ^ h, k)-z(g, h)
            a[g, h, k] = (17*phases[g, h, k]+gauge*cob) % 34
        untwisted_errors = 0
        for g, h, k, l in product(G, repeat=4):
            rest = a[g, h ^ k, l]+a[g, h, k]-a[g, h, k ^ l]-a[g ^ h, k, l]
            assert (sign(g)*a[h, k, l]+rest) % 34 == 0
            if (a[h, k, l]+rest) % 34:
                untwisted_errors += 1
        if gauge:
            assert untwisted_errors > 0
    print("4096 twisted identities passed in both gauges.")
    print(f"Missing the twist fails on {untwisted_errors} quadruples in the second gauge.")


def test_balance():
    count = 0
    for p, q, u, v0 in product(range(1, 9), repeat=4):
        ratio = Fraction(p, q)
        move = Fraction(u, v0)
        next_ratio = ratio*move**2
        a, b = ratio.denominator, ratio.numerator
        c, d = next_ratio.denominator, next_ratio.numerator
        assert ratio*a/b == next_ratio*c/d == 1
        # Equal additions per side, sizes k for the first and l for the second.
        root = Fraction(b, d)*move
        k, l = root.denominator, root.numerator
        assert a*b*k*k == c*d*l*l
        assert move*c*l/(a*k) == 1
        count += 1
    print(f"{count} rational cut shifts balanced on both sides.")


def test_slow_tail():
    # Diagonal action on a finite truncation of the transformed spin flip.
    t, n, m = 0.23, 3, 13
    weights = [1/(j*log(j+1)**2) for j in range(n+1, m+1)]
    bound = 2*abs(sin(4*t*sum(weights)))
    maxnorm = 0
    for signs in product((-1, 1), repeat=m-n):
        energy = sum(x*y for x, y in zip(weights, signs))
        # Commutator with X_0 is a diagonal difference times a permutation.
        diff = cmath.exp(4j*t*energy)-cmath.exp(-4j*t*energy)
        maxnorm = max(maxnorm, abs(diff))
    assert maxnorm+1e-13 >= bound > 0
    print(f"Truncated commutator norm = {maxnorm:.10f}, lower estimate = {bound:.10f}")


def perm(k, j):
    if j == 0:
        return k
    return j-1 if 1 <= j <= k else j


def inv(k, j):
    if j == k:
        return 0
    return j+1 if 0 <= j < k else j


def test_escape():
    for k in range(1, 60):
        assert perm(k, -inv(k, k)) == k
        for j in range(-80, 81):
            assert inv(k, perm(k, j)) == j
            x = perm(k, j)
            swapped = {k: k+1, k+1: k}.get(x, x)
            assert swapped == perm(k+1, j)
            if -k <= j < k:
                assert perm(k, -inv(k, j)) == -j-1
    print("59 finite permutations. The defect stays at k while [-k,k-1] reflects about a bond.")


if __name__ == "__main__":
    test_finite_group()
    test_balance()
    test_slow_tail()
    test_escape()
