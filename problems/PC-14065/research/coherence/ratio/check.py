"""Verify the finite replacement including spectators in ordinary Pauli space.

Only Python's standard library is needed. Keep assertions enabled.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product


def add(out, word, coeff):
    """Store Pauli-normalized coefficients. Spin axes are 1, 2, 3."""
    key = tuple(sorted(word))
    assert len({x for x, _ in key}) == len(key)
    out[key] += coeff / (2 ** len(word))


def current(out, spectators, i, j, axis, coeff):
    a, b = axis % 3 + 1, (axis + 1) % 3 + 1
    add(out, spectators + [(i, a), (j, b)], coeff)
    add(out, spectators + [(i, b), (j, a)], -coeff)


def deriv_twice(density):
    """Compute 2i[H,density] directly in the full position basis."""
    out = defaultdict(F)
    for word, value in density.items():
        if not value:
            continue
        w = dict(word)
        for i in {x + off for x in w for off in (-1, 0)}:
            for a in (1, 2, 3):
                b, c = w.get(i, 0), w.get(i+1, 0)
                mismatch = [u for u in (b, c) if u not in (0, a)]
                if len(mismatch) != 1:
                    continue
                sign = -1 if (mismatch[0]-a) % 3 == 1 else 1
                v = w.copy()
                v[i], v[i+1] = b ^ a, c ^ a
                key = tuple(sorted((k, u) for k, u in v.items() if u))
                out[key] += sign * value
    return out


def T(axis):
    for b in (1, 2, 3):
        if b != axis:
            yield b, b, axis, 1
            yield axis, b, b, -1


def verify(m, p, R):
    f = {n: F((R+1-n)**2, (R-1)**2) for n in range(2, R+1)}
    f[1] = F(1)
    f[R+1] = F(0)
    delta = {n: f[n]-f[n+1] for n in range(1, R+1)}
    A, target, J = defaultdict(F), defaultdict(F), defaultdict(F)
    for shift, axis in product(range(2), (1, 2, 3)):
        # Two overlapping translates with nonconstant signed coefficients.
        c = F((-1)**(shift+axis)*(2*axis+shift), 7)
        old = [(20*(i-p)+shift, (i+axis) % 3+1) for i in range(m) if i != p]
        x = shift
        current(J, old, x, x+1, axis, c)
        for n in range(2, R+1):
            for a in range(1, n):
                for b, g, e, s in T(axis):
                    triple = [(x, b), (x+a, g), (x+n, e)]
                    add(A, old+triple, c*f[n]*s)
                    # Equation (7).
                    for i, (k, u) in enumerate(old):
                        rem = old[:i]+old[i+1:]+triple
                        current(target, rem, k-1, k, u, 2*c*s*f[n])
                        current(target, rem, k, k+1, u, -2*c*s*f[n])
        # Equation (5).
        for n in range(1, R+1):
            current(target, old, x, x+n, axis, c*(delta[n]+f[n+1]/2))
            current(target, old, x+1, x+1+n, axis, -c*f[n+1]/2)
        # Equation (6), first row. Expand delta and difference separately.
        for n in range(3, R+2):
            for a in range(2, n):
                for b, g, e, s in T(axis):
                    for h, val in ((0, delta[n-1]-f[n-1]), (-1, f[n-1])):
                        rem = old+[(x+h+a, g), (x+h+n, e)]
                        current(target, rem, x+h, x+h+1, b, 2*c*s*val)
        # Equation (6), second row.
        for n in range(2, R+1):
            for a in range(1, n):
                for b, g, e, s in T(axis):
                    rem = old+[(x, b), (x+a, g)]
                    current(target, rem, x+n, x+n+1, e, -2*c*s*delta[n])

    actual = deriv_twice(A)
    for w, value in J.items():
        actual[w] += value
    expected = {w: a for w, a in target.items() if a}
    assert {w: a for w, a in actual.items() if a} == expected
    print(f"slots={m}  active={p+1}  R={R}  words={len(expected):5d}  exact match")


if __name__ == "__main__":
    for test in [(1, 0, 2), (1, 0, 6), (2, 0, 5), (2, 1, 5),
                 (3, 1, 6), (5, 2, 4), (6, 4, 5)]:
        verify(*test)
