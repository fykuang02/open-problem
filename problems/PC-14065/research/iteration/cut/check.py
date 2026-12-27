"""Pauli word check for the zero-momentum derivative and exact residual."""
from collections import defaultdict
from fractions import Fraction as F


def accumulate(out, word, value):
    i, j = 0, len(word)
    while not word[i]:
        i += 1
    while not word[j - 1]:
        j -= 1
    out[tuple(word[i:j])] += value


def derivative(density):
    """i[sum S.S, density] in the translation quotient."""
    out = defaultdict(F)
    for word, value in density.items():
        w = [0, *word, 0]
        for i in range(len(w)-1):
            for a in (1, 2, 3):
                mismatched = [b for b in w[i:i+2] if b not in (0, a)]
                if len(mismatched) != 1:
                    continue
                sign = -1 if (mismatched[0]-a) % 3 == 1 else 1
                v = w.copy()
                v[i] ^= a
                v[i+1] ^= a
                accumulate(out, v, sign * value / 2)
    return out


def check(R):
    h = sum(F(16, 4*m-1) for m in range(2, R+1))
    delta = {m: F(16, 4*m-1)/h for m in range(2, R+1)}
    density = defaultdict(F)
    f = F(0)
    size = F(0)
    for n in range(R, 1, -1):
        f += delta[n]
        size += (n-1)*f*f/16
        for a in range(1, n):
            for u in (1, 2, 3):
                w = [0]*(n+1)
                w[0], w[a], w[n] = u, u, 3
                density[tuple(w)] += f/8
                w[0], w[a], w[n] = 3, u, u
                density[tuple(w)] -= f/8
    assert f == 1 and sum(v*v for v in density.values()) == size
    error = derivative(density)
    error[(1, 2)] += F(1, 8)
    error[(2, 1)] -= F(1, 8)
    e2 = defaultdict(F)
    e4 = defaultdict(F)
    for w, v in error.items():
        if not v:
            continue
        n = len(w)-1
        count = len(w)-w.count(0)
        if count == 2:
            assert v == delta[n]/8 * {(1, 2): 1, (2, 1): -1}[(w[0], w[-1])]
            e2[n] += 4*v*v
        else:
            assert count == 4 and (w[1] != 0 or w[-2] != 0)
            e4[n-1] += 4*v*v
    for m, d in delta.items():
        assert e2[m] == d*d/8
        assert e4[m] == (4*m-3)*d*d/16
    assert sum(e2.values())+sum(e4.values()) == 1/h
    print(f"R={R:2d}   exact squared residual = {1/h}")


if __name__ == "__main__":
    for R in (2, 3, 4, 5, 8, 12, 16):
        check(R)
